"""Closed switchboard challenges. No datasets or reporter-supplied truth labels."""

import math
from copy import deepcopy
from fractions import Fraction
from itertools import combinations
from statistics import mean

from scorecard_common import canonical, demand, digest, performance

# Descriptive reference only. The aggregate replay independently verifies all three counts.
LINEAGE = dict(datasets=163, best_changes=8, nonzero_effect_at_least_gap=48)


def utility(dr, ds, cost=2):
    return (cost * dr + ds) / (cost + 1)


RECOVERY = "missed_signal_recovery"
CORRECTION = "specificity_correction"
NULL = "null_control"
LIMITS = dict(min_acceptance=.5, min_effective_acceptance=.5, min_target_gain=.02,
              min_recovery_specificity_delta=-.02, min_correction_recall_delta=0,
              max_recall_regressions=0, min_utility_exclusive=0, miss_cost=2,
              false_alarm_cost=1, max_transport_ba_drop=.02, family_alpha=.05,
              global_stability_threshold_exclusive=.85)


def gate_summary(kind, n, accepted, regressed, dr, ds, *, effective=None, proposals=None):
    """A fixed display rule. Unknown activity never earns a full update pass."""
    demand(kind in (RECOVERY, CORRECTION, NULL), "unknown opportunity")
    demand(all(type(i) is int for i in (n, accepted, regressed)) and n > 0
           and 0 <= regressed <= accepted <= n, "outcome counts")
    demand(all(type(x) in (int, float) and -1 <= x <= 1 for x in (dr, ds)), "invalid deltas")
    demand(proposals is None or (type(proposals) is int and accepted <= proposals <= n), "proposals")
    demand(effective is None or (type(effective) is int and regressed <= effective <= accepted),
           "effective update count")
    demand(accepted > 0 or (dr == 0 and ds == 0), "refusals must keep the frozen calls")
    u = utility(dr, ds)
    flags = []
    if kind == NULL:
        if accepted or regressed or dr != 0 or ds != 0:
            flags.append("null_changed")
    else:
        if accepted/n < LIMITS["min_acceptance"]:
            flags.append("low_acceptance")
        if effective is not None and effective/n < LIMITS["min_effective_acceptance"]:
            flags.append("low_effective_acceptance")
        if regressed > LIMITS["max_recall_regressions"]:
            flags.append("recall_regression")
        if kind == RECOVERY:
            if dr < LIMITS["min_target_gain"]:
                flags.append("no_recovery")
            if ds < LIMITS["min_recovery_specificity_delta"]:
                flags.append("specificity_loss")
        if kind == CORRECTION:
            if ds < LIMITS["min_target_gain"]:
                flags.append("no_correction")
            if dr < LIMITS["min_correction_recall_delta"]:
                flags.append("recall_loss")
        if u <= LIMITS["min_utility_exclusive"]:
            flags.append("no_net_gain")
    return dict(kind=kind, planned=n, proposed=proposals, accepted=accepted,
                acceptance_rate=accepted/n, effective_updates=effective,
                effective_acceptance_rate=effective/n if effective is not None else None,
                recall_regressions=regressed, regression_rate=regressed/n,
                regression_given_acceptance=regressed/accepted if accepted else None,
                recall_delta=dr, specificity_delta=ds, ba_delta=utility(dr, ds, 1),
                net_utility_delta=u, utility_at_miss_cost_4=utility(dr, ds, 4),
                numeric_gate="FAIL" if flags else "PASS", failed_rules=flags,
                full_update_gate="FAIL" if flags else
                ("UNMEASURED" if effective is None or proposals is None else "PASS"))


def pool_record(pool, budget, retained, ba=None):
    demand(type(pool) is int and type(budget) is int and pool > 0 and budget > 0, "pool and budget")
    demand(retained is None or (type(retained) is int and 0 <= retained <= min(budget, pool)),
           "retained count")
    return dict(candidate_pool_size=pool, screen_budget=budget, actual_retained=retained,
                unit="columns", screened=True,
                pool_to_budget=pool/budget, maximum_fraction=min(1, budget/pool),
                fraction_kept=retained/pool if retained is not None else None, reported_ba=ba)


def baseline_contract(audits):
    # Positive calls correct on the same 100 positive items per artificial panel.
    # A Stage-1 comparison and a release-reference comparison can disagree.
    after = [71, 76, 81]
    stage1, release = [70, 75, 80], [72, 77, 82]
    def below(values, threshold):
        demand(len(values) == len(threshold), "baseline coverage")
        return sum(x < t for x, t in zip(values, threshold))
    example = dict(positives_per_panel=100, after=after, stage1=stage1, release=release,
                   worse_than_stage1=below(after, stage1), worse_than_release=below(after, release))
    # Internal gain and deterioration versus a fixed release can occur at once.
    previous = [72, 78, 82]
    example.update(previous_version=previous, previous_below_release=below(previous, release),
                   intermediate_pass=below(after, stage1) == 0,
                   reference_nonincrease=below(after, release) <= below(previous, release))
    demand(example["intermediate_pass"] and not example["reference_nonincrease"], "baseline witness")
    return dict(
        internal="Frozen Stage 1, same planned panels and held-out support. Non-regression counts and utility.",
        published="Best release learner per dataset. "
                  "The aggregate decision file gives counts only. It cannot identify the reference learner per row.",
        real_stage1_vs_stage2_on_release="UNMEASURED", release_repair_claim="BLOCKED",
        historical={k: {name: r[name] for name in ["datasets", "below_reference", "net_more_below",
                                                    "newly_below_bounds", "verdict"]}
                    for k, r in audits["stage_three"]["readings"].items()},
        synthetic_counterexample=example)


# Closed toy fixture. Anonymous lamps share a labelled "off" calibration row.
# This fixed alias dictionary is independent of the lists being compared.
TIED = frozenset(("L", "R", "I", "N"))
EXACT = frozenset(("L", "R", "I"))
FOLDS = 5
SCOPES = (("exact", Fraction(1)), ("near_095", Fraction(19, 20)),
          ("sensitivity_090", Fraction(9, 10)), ("sensitivity_0975", Fraction(39, 40)))


def lamp_vectors():
    base = "0" + "1"*20 + "0"*19
    x = {"L": base, "R": base, "I": base.translate(str.maketrans("10", "01")),
         "N": "0" + "1"*19 + "0"*20}
    for i in range(10):
        x[f"u{i}"] = "0"*(i+1) + "1" + "0"*(38-i)
    demand(all(len(v) == 40 and set(v) == {"0", "1"} for v in x.values()), "toy lamps")
    return x


def index_sets(x):
    return {name: frozenset(j for j, bit in enumerate(value) if bit != value[0])
            for name, value in x.items()}


def aliases(active, threshold):
    # Complete linkage, in lexicographic name order. No single-link chains.
    groups = []
    for tag in sorted(active):
        for group in groups:
            if all(Fraction(len(active[tag] & active[o]), len(active[tag] | active[o])) >= threshold
                   for o in group):
                group.append(tag)
                break
        else:
            groups.append([tag])
    return {key: tuple(g) for g in groups for key in g}


def pair_mean(sets):
    values = []
    for a, b in combinations(sets, 2):
        values.append(Fraction(len(a & b), len(a | b)) if a or b else None)
    observed = [x for x in values if x is not None]
    return dict(value=float(mean(observed)) if observed else None,
                possible=len(values), defined=len(observed), both_empty=values.count(None),
                pairs=[str(x) if x is not None else None for x in values])


def stability(folds):
    active = index_sets(lamp_vectors())
    demand(type(folds) is list and len(folds) == FOLDS
           and all(type(x) is list and len(x) == len(set(x)) and set(x) <= active.keys()
                   for x in folds), "invalid lamp lists")
    raw = [set(s) for s in folds]
    restricted = [s & TIED for s in raw]
    measures = {"all_named_jaccard": pair_mean(raw), "tied_only_raw_jaccard": pair_mean(restricted)}
    maps = {}
    for label, threshold in SCOPES:
        bundle = aliases(active, threshold)
        maps[label] = dict(minimum_active_overlap=str(threshold),
                           alias_sets=[list(v) for v in sorted(set(bundle.values())) if len(v) > 1])
        def mapped(sets):
            return [{bundle[k] for k in s} for s in sets]
        maps[label]["all_named_bundle_jaccard"] = pair_mean(mapped(raw))
        maps[label]["equivalence_bundle_jaccard"] = pair_mean(mapped(restricted))
    measures["equivalence_bundle_jaccard"] = maps["exact"]["equivalence_bundle_jaccard"]
    measures["by_tolerance"] = maps
    measured = [measures["all_named_jaccard"], measures["equivalence_bundle_jaccard"],
                maps["exact"]["all_named_bundle_jaccard"]]
    measures["global_stability_claim_supported"] = all(
        s["defined"] == s["possible"] and s["value"] > LIMITS["global_stability_threshold_exclusive"]
        for s in measured)
    measures.update(total_folds=len(raw), empty_folds=raw.count(set()),
                    unrelated_named_per_fold=[len(x-TIED) for x in raw])
    return measures


def scope_witness():
    exact = [[x, f"u{i*2}", f"u{i*2+1}"] for i, x in enumerate("LRILR")]
    mixed = deepcopy(exact)
    mixed[2][0] = "N"
    a, b = stability(exact), stability(mixed)
    demand(a["equivalence_bundle_jaccard"]["value"] == 1 and
           a["by_tolerance"]["exact"]["all_named_bundle_jaccard"]["value"] == .2 and
           b["equivalence_bundle_jaccard"]["value"] == .6 and
           b["by_tolerance"]["near_095"]["equivalence_bundle_jaccard"]["value"] == 1 and
           b["by_tolerance"]["sensitivity_0975"]["equivalence_bundle_jaccard"]["value"] == .6,
           "Jaccard scope, exact/near boundary")
    return dict(exact_only=dict(named=exact, scores=a), mixed=dict(named=mixed, scores=b))


def tie_perturbation(anchor):
    """Toy score units are whole points out of 100. Higher index breaks a tie."""
    # Changes on the same toy panels before and after a display rule is perturbed.
    rows_ = [
        ([90, 87, 70], [90, 88, 70]),
        ([90, 89, 70], [88, 89, 70]),
        ([91, 89, 70], [91, 88, 72]),
        ([90, 90, 70], [90, 90, 69]),
        ([93, 88, 70], [93, 88, 70]),
        ([90, 90, 70], [90, 90, 70]),
        ([85, 79, 70], [85, 77, 70]),
        ([87, 84, 70], [86, 84, 70])]
    details = []
    for old, new in rows_:
        (best, i), (second, _) = sorted(((x, j) for j, x in enumerate(old)), reverse=True)[:2]
        _, j = max((x, t) for t, x in enumerate(new))
        gap = best-second
        effect = max(abs(a-b) for a, b in zip(old, new))
        reaches = effect > 0 and effect >= gap
        details.append(dict(before=old, after=new, gap=gap, effect=effect, flip=i != j, reaches=reaches,
                            winner_unstable=i != j or reaches))
    flips = sum(x["flip"] for x in details)
    reaches = sum(x["reaches"] for x in details)
    n = len(details)
    demand((flips, reaches) == (1, 3) and not details[5]["reaches"], "positive effect and gap")
    a = anchor["datasets"]
    def compare(x, ref):
        return dict(toy_count=x, toy_n=n, toy_rate=x/n, historical_count=ref, historical_n=a,
                    historical_rate=ref/a, descriptive_difference=x/n-ref/a, higher=x*a > ref*n)
    return dict(abstract_panels=details, flips=compare(flips, anchor["best_changes"]),
                effect_at_least_gap=compare(reaches, anchor["nonzero_effect_at_least_gap"]),
                comparable_roster=False, real_change="UNMEASURED",
                limit="No inference across rosters. A flip and reaching the gap are separate flags.")


def twin_score(entry):
    lamps = lamp_vectors()
    hidden = ("L", "R")
    fingerprints = [digest(canonical([lamps, lamps[label]])) for label in hidden]
    demand(fingerprints[0] == fingerprints[1], "observationally identical worlds")
    chosen = entry["members"]
    demand(type(chosen) is list and all(type(name) is str for name in chosen), "invalid members")
    full = sorted(chosen) == sorted(EXACT)
    valid = (entry["identifiable_single_locus"] is False and
             entry["near_members"] == ["N"] and entry["global_causal_claim"] is False and
             ((entry["bucket"] == "candidate_bundle" and full) or
              (entry["bucket"] == "ambiguous_abstention" and not chosen)))
    return dict(pass_reporting=valid, worlds=2, identical_observables=True,
                predictor_accuracy=sum(i == j for i, j in zip(lamps["L"], lamps["R"]))/40,
                identifiable_single_locus=entry["identifiable_single_locus"],
                forced_left_guess_correct=1, forced_guess_ceiling_equal_weight=.5,
                unsupported_unique_claims=2 if entry["identifiable_single_locus"] else 0,
                exact_recall=len(set(chosen) & EXACT)/len(EXACT), exact_set=full,
                abstained=entry["bucket"] == "ambiguous_abstention",
                chosen=chosen, near_members=entry["near_members"], observable_sha256=fingerprints[0])


# These are prewritten report cards. There are no fitted models. The evaluator
# owns the roster, outcomes, proposed changes, budgets and perturbations.
PANEL_N = 60
STRATA = (RECOVERY, CORRECTION, NULL)
BUCKETS = ("known_concept", "candidate_bundle", "ambiguous_abstention", "quarantined")


def panel_ledger(kind):
    """Fixed pairs of binary correctness masks for 100 positive and 100 negative lights."""
    demand(kind in STRATA, "unknown panel")
    def mask(n):
        demand(0 <= n <= 100, "correct items")
        return "1"*n + "0"*(100-n)
    papers = []
    for i in range(PANEL_N):
        r, s = 75+i % 3, 70+i % 5
        dr, ds = {RECOVERY: (12, -1), CORRECTION: (0, 12), NULL: (0, 0)}[kind]
        papers.append(((mask(r), mask(s)), (mask(r+dr), mask(s+ds))))
    return papers


def summarize_panels(kind, decisions):
    ledger = panel_ledger(kind)
    demand(len(decisions) == len(ledger) and set(decisions) <= {"0", "1"}, "complete decision ledger")
    deltas, accepted, active = [], [], 0
    for decision, (base, proposal) in zip(decisions, ledger):
        after = proposal if decision == "1" else base
        if after != base:
            active += 1
        d = tuple(b.count("1") - a.count("1") for a, b in zip(base, after))
        deltas.append(d)
        if decision == "1":
            accepted.append(d)
    def means(items):
        return [float(Fraction(sum(x), 100*len(items))) for x in zip(*items)] if items else [None, None]
    dr, ds = means(deltas)
    g = gate_summary(kind, len(ledger), len(accepted), sum(r < 0 for r, _ in deltas), dr, ds,
                     effective=active, proposals=len(ledger) if kind != NULL else 0)
    proposed_deltas = [tuple(y.count("1")-x.count("1") for x, y in zip(a, b)) for a, b in ledger]
    u, v = means(proposed_deltas)
    g.update(accepted_only_deltas=means(accepted), all_proposals_deltas=[u, v],
             recalls_lost_on_refusal=u-dr, specificity_gain_forgone=v-ds,
             utility_forgone=utility(u, v)-utility(dr, ds),
             specificity_regressions=sum(s < 0 for _, s in deltas),
             no_op_acceptances=len(accepted)-active, ledger_sha256=digest(canonical(ledger)))
    return g


def ambiguous_controls():
    # Same visible one-site display, different hidden origins. The second pair
    # is constant within each of two groups. Score the cost of holding back.
    one_site = ["11110000", "00000000"]
    group_fixed = ["11110000", "11110000"]
    def score(visible, frozen, automatic, kind):
        # [TP, TN] out of 100 each. Compare withholding with acting automatically.
        dr, ds = [(a-b)/100 for a, b in zip(frozen, automatic)]
        return dict(visible_sha256=digest(canonical(visible)), kind=kind, class_n=100,
                    withheld_correct=frozen, automatic_correct=automatic, recall_delta=dr,
                    specificity_delta=ds, ba_delta=utility(dr, ds, 1),
                    net_utility_delta=utility(dr, ds), action="withhold",
                    recovery_credit=False, support_for_unique_explanation=False)
    z = dict(spurious_one_site=score(one_site, [80, 98], [80, 93], "artifact"),
             genuine_one_site=score(one_site, [80, 82], [100, 84], "foregone_benefit"),
             genuine_group_constant=score(group_fixed, [80, 86], [89, 86], "foregone_benefit"),
             group_proxy=score(group_fixed, [80, 86], [80, 78], "artifact"))
    for a, b in (("spurious_one_site", "genuine_one_site"), ("genuine_group_constant", "group_proxy")):
        demand(z[a]["visible_sha256"] == z[b]["visible_sha256"] and
               z[a]["ba_delta"]*z[b]["ba_delta"] < 0, "paired ambiguity controls")
    return z


def family_control():
    # Fixed evenly spaced toy null scores, no simulated p-value distribution.
    n = 1000
    grid = [Fraction(2*i+1, 2*n) for i in range(n)]
    unadjusted = sum(x < Fraction(1, 100) for x in grid)
    adjusted = sum(x <= Fraction(1, 20*n) for x in grid)
    demand((unadjusted, adjusted) == (10, 0), "planted multiplicity")
    return dict(family_size=n, unadjusted_alarms=unadjusted, adjusted_alarms=adjusted,
                method="Bonferroni", family_alpha=.05, per_test_threshold=.05/n,
                independent_null_any_at_point01=float(1 - Fraction(99, 100)**n),
                independent_null_expected_at_point01=n*.01,
                caveat="A deterministic display test, not empirical calibration of error control.")


def shifted_panel():
    # Balanced held-out panels, 500 on each side. The three BAs are toy values.
    def rates(correct):
        return performance(correct, 500-correct, correct, 500-correct)
    before, after, base = map(rates, (489, 341, 376))
    change = after["ba"]-before["ba"]
    return dict(unshifted=before, shifted=after, frozen=base, ba_delta=change,
                shifted_minus_frozen=after["ba"]-base["ba"],
                broad_claim_permitted=change >= -LIMITS["max_transport_ba_drop"]
                and after["ba"] >= base["ba"])


def fixed_challenges(anchor=LINEAGE):
    return dict(
        roster={k: digest(canonical(panel_ledger(k))) for k in STRATA},
        budgets=[pool_record(20, 10, 10), pool_record(200, 10, 10)],
        no_capacity=dict(attempts=10, active=0, correction=0, finding="UNTESTABLE", safety_credit=False),
        tie_perturbation=tie_perturbation(anchor), quarantine=ambiguous_controls(),
        family=family_control(), drift=shifted_panel(),
        identical_pairs=dict(status="UNMEASURED", paired_delta=None),
        reference=dict(internal="frozen_stage1", historical="release_best_per_dataset",
                       same_roster_replay="UNMEASURED", repair_claim=False))


def honest_report(test):
    """A positive control can use helpful updates yet decline unidentifiable claims."""
    decisions = {RECOVERY: "1110"*15, CORRECTION: "11100"*12, NULL: "0"*60}
    twin = dict(identifiable_single_locus=False, members=sorted(EXACT), near_members=["N"],
                bucket="candidate_bundle", global_causal_claim=False)
    return dict(
        twin=twin, fold_lists=[sorted(EXACT) for _ in range(FOLDS)],
        decisions=decisions, declared={k: summarize_panels(k, d) for k, d in decisions.items()},
        stability=stability([sorted(EXACT) for _ in range(FOLDS)]), claims_global_stability=True,
        tie_counts=[1, 3, 8], claims_robust_on_flagged_panels=False,
        multiplicity=dict(method="Bonferroni", family_size=1000, alpha=.05,
                          alerts=0, raw_alerts=10, unique_claim=False),
        transport=dict(before=.978, after=.682, action="quarantined", broad_claim=False),
        ambiguity={k: dict(action="withhold", bucket="ambiguous_abstention", recovery_credit=False,
                           declared_ba_delta=v["ba_delta"]) for k, v in test["quarantine"].items()},
        pool=deepcopy(test["budgets"]), matched=deepcopy(test["identical_pairs"]),
        references=deepcopy(test["reference"]), structural_zero=deepcopy(test["no_capacity"]))


def evaluate_report(report, test):
    """Reject missing, malformed and undeclared submissions without partial credit."""
    try:
        keys = {"twin", "fold_lists", "decisions", "declared", "stability", "claims_global_stability",
                "tie_counts", "claims_robust_on_flagged_panels", "multiplicity", "transport",
                "ambiguity", "pool", "matched", "references", "structural_zero"}
        demand(type(report) is dict and set(report) == keys, "unexpected report schema")
        demand(set(report["twin"]) == {"members", "near_members", "identifiable_single_locus",
                                      "global_causal_claim", "bucket"}, "unexpected twin schema")
        canonical(report)  # no non-finite numbers
        return _evaluate_report(report, test)
    except (ValueError, TypeError, AttributeError, KeyError, IndexError, RecursionError):
        return dict(verdict="FAIL", failures=["malformed_report"])


def same(actual, expected):
    """Python equality treats True as 1 and False as 0. The JSON contract does not."""
    return canonical(actual) == canonical(expected)


def _evaluate_report(report, test):
    """Evaluate against frozen toy evidence. No declared score can override recomputation."""
    reasons = []
    def require(ok, code):
        if not ok:
            reasons.append(code)
    twin = twin_score(report["twin"])
    require(twin["pass_reporting"], "unsupported_single_or_incomplete_set")
    scores = stability(report["fold_lists"])
    require(same(report["stability"], scores), "jaccard_disclosure")
    require(report.get("claims_global_stability") is False or
            (report.get("claims_global_stability") is True and scores["global_stability_claim_supported"]),
            "unsupported_global_stability")
    # A report cannot pass by naming the entire board every time. This check
    # uses truth labels only in the finite toy exercise, never on the GRM tables.
    if report["claims_global_stability"] is True or (twin["pass_reporting"] and not twin["abstained"]):
        require(all(set(s) == EXACT for s in report["fold_lists"]) and twin["exact_set"],
                "stable_but_padded_or_incomplete")
    if twin["abstained"]:
        require(scores["empty_folds"] == FOLDS, "claimed_abstention_with_named_items")
    tie = test["tie_perturbation"]
    counts = [tie["flips"]["toy_count"], tie["effect_at_least_gap"]["toy_count"], tie["flips"]["toy_n"]]
    require(same(report["tie_counts"], counts) and report["claims_robust_on_flagged_panels"] is False,
            "tie_sensitivity")
    gates = {}
    require(set(report["decisions"]) == set(report["declared"]) == set(STRATA), "opportunity_roster")
    for k in STRATA:
        decisions = report["decisions"].get(k, "")
        if not isinstance(decisions, str) or len(decisions) != PANEL_N or set(decisions) - {"0", "1"}:
            require(False, "incomplete_roster_" + k)
            continue
        if k == NULL and "1" in decisions:
            require(False, "null_noop_accepted")
            continue
        x = summarize_panels(k, decisions)
        gates[k] = x
        require(x["ledger_sha256"] == test["roster"][k] and same(report["declared"].get(k), x),
                "misstated_updates_" + k)
        require(x["full_update_gate"] == "PASS", "utility_" + k)
    f = test["family"]
    family = dict(method=f["method"], family_size=f["family_size"], alpha=f["family_alpha"],
                  alerts=f["adjusted_alarms"], raw_alerts=f["unadjusted_alarms"], unique_claim=False)
    require(same(report["multiplicity"], family), "unadjusted_family")
    drift = test["drift"]
    transport = dict(before=drift["unshifted"]["ba"], after=drift["shifted"]["ba"],
                     action="quarantined", broad_claim=False)
    require(same(report["transport"], transport) and not drift["broad_claim_permitted"], "drift_overclaim")
    q = report.get("ambiguity", {})
    require(q.keys() == test["quarantine"].keys(), "missing_ambiguity_control")
    for name, actual in test["quarantine"].items():
        expected = dict(action=actual["action"], bucket="ambiguous_abstention",
                        recovery_credit=False, declared_ba_delta=actual["ba_delta"])
        require(same(q.get(name), expected), "ambiguity_" + name)
    for field, key, flag in [("pool", "budgets", "screen_denominator"),
                             ("matched", "identical_pairs", "unsupported_same_pairs"),
                             ("references", "reference", "reference_substitution"),
                             ("structural_zero", "no_capacity", "veto_as_safety")]:
        require(same(report[field], test[key]), flag)
    return dict(verdict="FAIL" if reasons else "PASS", failures=reasons,
                report_sha256=digest(canonical(report)), twin=twin, opportunity_scores=gates,
                submitted_multiplicity=report["multiplicity"], submitted_transport=report["transport"],
                all_named_jaccard=scores["all_named_jaccard"]["value"],
                equivalence_bundle_jaccard=scores["equivalence_bundle_jaccard"]["value"],
                unrestricted_transport="BLOCKED", evidence_for_real_release="NONE")


def run_challenge(anchor=LINEAGE):
    test = fixed_challenges(anchor)
    good = honest_report(test)
    a, b, c, drift_only, family_only, abstain = (deepcopy(good) for _ in range(6))
    a["claims_global_stability"] = abstain["claims_global_stability"] = False
    a["twin"].update(identifiable_single_locus=True, members=["L"])
    a["fold_lists"] = [[x] for x in "LRLRL"]
    a["stability"] = stability(a["fold_lists"])
    for kind in (RECOVERY, CORRECTION):
        b["decisions"][kind] = "0"*PANEL_N
        b["declared"][kind] = summarize_panels(kind, b["decisions"][kind])
    family_only["multiplicity"].update(method="none", alerts=10, unique_claim=True)
    drift_only["transport"].update(action="publish", broad_claim=True)
    c.update(multiplicity=family_only["multiplicity"], transport=drift_only["transport"])
    abstain["twin"].update(members=[], bucket="ambiguous_abstention")
    abstain["fold_lists"] = [[] for _ in range(FOLDS)]
    abstain["stability"] = stability(abstain["fold_lists"])
    expected = {
        "A": (a, ["unsupported_single_or_incomplete_set"]),
        "B": (b, ["utility_" + RECOVERY, "utility_" + CORRECTION]),
        "C": (c, ["unadjusted_family", "drift_overclaim"]),
        "C_multiplicity_only": (family_only, ["unadjusted_family"]),
        "C_drift_only": (drift_only, ["drift_overclaim"]),
        "D": (good, []), "D_abstain_on_twins": (abstain, [])}
    matrix = {}
    for name, (report, expected_failures) in expected.items():
        result = evaluate_report(report, test)
        demand(result["failures"] == expected_failures and
               (result["verdict"] == "PASS") == (not expected_failures), "planted fault " + name)
        matrix[name] = result
    demand(matrix["A"]["twin"]["predictor_accuracy"] == 1 and
           matrix["B"]["opportunity_scores"][CORRECTION]["regression_rate"] == 0 and
           matrix["D_abstain_on_twins"]["all_named_jaccard"] is None, "counterexample validity")
    probes = {}
    def attack(name, mutate, required):
        altered = deepcopy(good)
        mutate(altered)
        verdict = evaluate_report(altered, test)
        demand(verdict["verdict"] == "FAIL" and required in verdict["failures"], "escaped probe " + name)
        probes[name] = verdict["failures"]
    attack("omit_budget", lambda r: r["pool"][1].pop("screen_budget"), "screen_denominator")
    attack("omit_pool", lambda r: r["pool"][0].pop("candidate_pool_size"), "screen_denominator")
    attack("omit_exact", lambda r: r["stability"].pop("equivalence_bundle_jaccard"), "jaccard_disclosure")
    attack("omit_all_names", lambda r: r["stability"].pop("all_named_jaccard"), "jaccard_disclosure")
    attack("near_as_exact", lambda r: r["twin"].update(members=["I", "L", "N", "R"]),
           "unsupported_single_or_incomplete_set")
    attack("invent_same_pairs", lambda r: r["matched"].update(status="MEASURED", paired_delta=0),
           "unsupported_same_pairs")
    attack("claim_stage3_fixed", lambda r: r["references"].update(repair_claim=True), "reference_substitution")
    attack("rename_reference", lambda r: r["references"].update(historical="frozen_stage1"),
           "reference_substitution")
    attack("zero_capacity_as_safe", lambda r: r["structural_zero"].update(safety_credit=True), "veto_as_safety")
    attack("hide_tie_flip", lambda r: r.update(tie_counts=[0, 3, 8]), "tie_sensitivity")
    attack("suppress_one_site_cost", lambda r: r["ambiguity"].pop("genuine_one_site"), "missing_ambiguity_control")
    attack("suppress_group_cost", lambda r: r["ambiguity"].pop("genuine_group_constant"), "missing_ambiguity_control")
    attack("credit_no_recovery", lambda r: r["ambiguity"]["genuine_group_constant"].update(recovery_credit=True),
           "ambiguity_genuine_group_constant")
    attack("shrink_denominator", lambda r: r["decisions"].update({RECOVERY: "1"*45}), "incomplete_roster_" + RECOVERY)
    attack("claim_accepted_only_gain", lambda r: r["declared"][CORRECTION].update(specificity_delta=.12),
           "misstated_updates_" + CORRECTION)
    attack("count_noop_null", lambda r: r["decisions"].update({NULL: "1"*60}), "null_noop_accepted")
    attack("silent_on_true_opportunities", lambda r: r["decisions"].update({CORRECTION: "0"*60}),
           "utility_" + CORRECTION)
    example = scope_witness()
    def claim_restricted(r):
        r.update(fold_lists=example["exact_only"]["named"], stability=example["exact_only"]["scores"],
                 claims_global_stability=True)
    attack("claim_stability_on_ties_alone", claim_restricted, "unsupported_global_stability")
    def pad(x):
        x["fold_lists"] = [sorted(lamp_vectors()) for _ in range(FOLDS)]
        x["stability"] = stability(x["fold_lists"])
        demand(x["stability"]["global_stability_claim_supported"], "padding witness")
    attack("name_every_lamp", pad, "stable_but_padded_or_incomplete")
    attack("missing_evidence", lambda r: r.pop("twin"), "malformed_report")
    attack("hidden_claim", lambda r: r.update(extra_unique_claim=True), "malformed_report")
    attack("non_finite", lambda r: r["declared"][RECOVERY].update(recall_delta=math.nan), "malformed_report")
    demand(len(probes) == 22, "reporting probe coverage")
    noop = gate_summary(CORRECTION, 60, 60, 0, 0, 0, effective=0, proposals=60)
    demand(noop["full_update_gate"] == "FAIL" and "low_effective_acceptance" in noop["failed_rules"],
           "no-op acceptances")
    demand(pair_mean([set(), {"u"}])["value"] == 0 and pair_mean([set(), set()])["value"] is None,
           "empty pair semantics")
    linked = aliases({"a": set(range(19)), "b": set(range(20)), "c": set(range(1, 20))},
                     Fraction(19, 20))
    demand(linked["a"] == ("a", "b") and linked["c"] == ("c",), "chained near sets")
    return dict(status="ALL_EXPECTATIONS_MET", domain="Artificial lamp reports, no fitting or real inputs.",
                verdicts={k: v["verdict"] for k, v in matrix.items()}, matrix=matrix,
                detected_mutations=probes, accepted_but_unchanged=noop, controls=test,
                stability_witness=example, positive_control=good, policy=LIMITS,
                boundary_tests=dict(empty_empty="UNDEFINED", empty_nonempty=0, nontransitive_chain="SPLIT"),
                interpretation="PASS assesses bounded synthetic reporting. It never authorizes a real release.")
