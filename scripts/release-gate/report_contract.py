"""Validate aggregate report disclosures without granting synthetic or release credit."""

from math import comb, isfinite

from aggregate_audit import LEARNERS
from scorecard_common import canonical, demand, digest, near
from synthetic_gates import BUCKETS, pair_mean


STAGED_FORMAT = "grm-staged-resid-v1"
BANDS = (.975, .95, .90, .85)
TOP_WEIGHTED = 50  # src/learn/eval.rs reports limited importance lists for RF and GBT.
COMPANIONS = {"bundle_report", "tie_sensitivity_summary"}
STAGED_FIELDS = set(BUCKETS) | {
    "format", "stage1_model_kind", "stage1_complexity", "stage2_trees", "fit_samples",
    "val_samples", "test_samples", "stage2_unique_patterns", "stage2_gated_candidates",
    "stage2_interaction_candidates", "stage2_quarantined_patterns", "guardrail",
    "sample_bucket_counts_all", "sample_bucket_counts_test", *COMPANIONS,
}


def count(value):
    demand(type(value) is int and value >= 0, "invalid_count")
    return value


def fraction(value):
    demand(type(value) in (int, float) and 0 <= value <= 1, "invalid_fraction")
    return value


def nonnegative(value):
    demand(type(value) in (int, float) and isfinite(value) and value >= 0, "invalid_magnitude")


def label(value):
    demand(type(value) is str and value.strip(), "invalid_label")


def names(values):
    demand(type(values) is list and all(type(v) is str and v for v in values)
           and len(set(values)) == len(values), "invalid_names")
    return frozenset(values)


def check_overlap(row, sets, *, verify_mean=True):
    """Empty-pair counts are knowable even when some near classes are unobserved."""
    possible = comb(len(sets), 2)
    empty = sum(not x for x in sets)
    undefined = comb(empty, 2)
    expected = dict(possible_pairs=possible, defined_pairs=possible-undefined,
                    both_empty_pairs=undefined, empty_displays=empty)
    demand(set(row) == {*expected, "mean"} and all(count(row[k]) == v for k, v in expected.items()),
           "jaccard_denominator")
    if not expected["defined_pairs"]:
        demand(row["mean"] is None, "undefined_overlap")
    else:
        value = fraction(row["mean"])
        # A pair with exactly one empty display contributes zero in every grouping.
        demand(value <= comb(len(sets)-empty, 2) / expected["defined_pairs"] + 1e-11, "jaccard_disclosure")
        demand(not verify_mean or near(value, pair_mean(sets)["value"]), "jaccard_disclosure")


def feature_classes(bundles, band, fit):
    """Check the exact sets and near-peer counts printed for each selected class."""
    demand(type(bundles) is list and band in BANDS, "bundle_schema")
    by_name, classes, similarities = {}, {}, {}
    for item in bundles:
        group = names(item["members"])
        active = count(item["active_samples"])
        demand(group and group not in classes and active < fit, "invalid_exact_bundle")
        classes[group] = active
        seen = set(group)
        peers = item["near_peers"]
        demand(type(peers) is list, "invalid_neighborhood")
        for peer in peers:
            other = names(peer["members"])
            demand(other and seen.isdisjoint(other), "duplicate_peer")
            seen.update(other)
            counts = peer["similarity"]
            i, u = count(counts["intersection"]), count(counts["union"])
            demand(0 < i <= active <= u < fit and i < u and i/u >= BANDS[-1]
                   and near(fraction(counts["jaccard"]), i/u), "invalid_near_similarity")
            similarities[group, other] = (i, u)
            for name in other:
                demand(by_name.setdefault(name, other) == other, "inconsistent_alias")
        for name in group:
            demand(by_name.setdefault(name, group) == group, "inconsistent_alias")
        rows = item["neighborhoods"]
        demand(type(rows) is list and [r["band"] for r in rows] == list(BANDS), "missing_near_band")
        for row in rows:
            total = sum(len(peer["members"]) for peer in peers if
                        peer["similarity"]["intersection"] / peer["similarity"]["union"] >= row["band"])
            demand(count(row["peers"]) == total, "near_peer_count")
        unique = active > 0 and len(group) == 1 and rows[BANDS.index(band)]["peers"] == 0
        demand(item["identifiable_single_feature"] is unique, "unsupported_singleton")
    # Intersection plus union counts the members of both sets, including repeats.
    totals = classes.copy()
    for (a, b), (i, u) in similarities.items():
        if b in classes:
            demand(similarities.get((b, a)) == (i, u), "asymmetric_near_similarity")
        implied = i + u - classes[a]
        demand(totals.setdefault(b, implied) == implied, "inconsistent_peer_count")
    return by_name, classes, similarities


def near_displays(displays, universe, tied, similarities, band):
    """The first lexicographic complete-link group must match every member."""
    groups, mapping = [], {}
    for group in sorted(universe, key=lambda x: min(x & tied)):
        for i, cluster in enumerate(groups):
            if all((group, peer) in similarities and
                   similarities[group, peer][0] / similarities[group, peer][1] >= band for peer in cluster):
                mapping[group] = i
                cluster.append(group)
                break
        else:
            mapping[group] = len(groups)
            groups.append([group])
    return [{mapping[group] for group in display} for display in displays]


def validate_bundle_report(report):
    """Check a serialized BundleReport using stable display names only."""
    fields = {"fit_samples", "off_sample", "feature_count", "identifiability_band", "tied_universe",
              "displays", "exact_bundles", "all_named_raw_jaccard", "all_named_exact_bundle_jaccard",
              "tied_only_raw_jaccard", "tied_only_exact_bundle_jaccard", "near_bundle_jaccard"}
    demand(type(report) is dict and set(report) == fields, "bundle_schema")
    count(report["off_sample"])  # May refer to a position outside the masked sample count.
    fit = count(report["fit_samples"])
    tied = names(report["tied_universe"])
    by_name, classes, similarities = feature_classes(report["exact_bundles"], report["identifiability_band"], fit)
    demand(fit > 0 and len(tied.union(by_name)) <= count(report["feature_count"]), "feature_denominator")
    raw = []
    demand(type(report["displays"]) is list, "invalid_displays")
    for display in report["displays"]:
        named = names(display["names"])
        demand(count(display["unrelated_names"]) == len(named - tied), "hidden_unrelated_names")
        raw.append(named)
    restricted = [s & tied for s in raw]
    exact = [{by_name[name] for name in s} for s in raw]
    tied_exact = [{by_name[name] for name in s} for s in restricted]
    demand(set().union(*exact) == set(classes), "bundle_coverage")
    check_overlap(report["all_named_raw_jaccard"], raw)
    check_overlap(report["all_named_exact_bundle_jaccard"], exact)
    check_overlap(report["tied_only_raw_jaccard"], restricted)
    check_overlap(report["tied_only_exact_bundle_jaccard"], tied_exact)
    # An unselected tied class can affect complete-link group membership.
    # Its full neighborhood is absent from the serialized display report.
    universe = {by_name.get(name) for name in tied}
    complete = universe <= classes.keys()
    bands = report["near_bundle_jaccard"]
    demand(type(bands) is list and [row["band"] for row in bands] == list(BANDS), "missing_near_band")
    for row in bands:
        sets = near_displays(tied_exact, universe, tied, similarities, row["band"]) if complete else tied_exact
        check_overlap(row["overlap"], sets, verify_mean=complete)
    return dict(displays=len(raw), exact_bundles=len(classes), near_means_verified=complete,
                all_named_jaccard=report["all_named_raw_jaccard"]["mean"],
                equivalence_bundle_jaccard=report["tied_only_exact_bundle_jaccard"]["mean"])


def validate_sensitivity(summary):
    """Recompute order flags and pooled split fractions from a TieSensitivitySummary."""
    fields = {"scheme", "learners", "original_winner", "exact_winner", "original_margin", "exact_margin",
              "winner_changed", "margin_narrowed", "tie_effect", "tie_effect_at_least_gap",
              "withhold_decisive_winner"}
    demand(set(summary) == fields, "tie_sensitivity_schema")
    rows = summary["learners"]
    demand(type(rows) is list and [r["learner"] for r in rows] == list(LEARNERS)
           and type(summary["scheme"]) is str and summary["scheme"], "learner_roster")
    changes = []
    for row in rows:
        before = fraction(row["original_balanced_accuracy"])
        after = fraction(row["exact_balanced_accuracy"])
        demand(type(row["change"]) in (int, float) and near(row["change"], after-before),
               "tie_delta")
        changes.append(abs(after-before))
        for key in ("original_split_ties", "exact_split_ties"):
            trace = row[key]
            if trace is None:
                continue
            basis = "same_partition" if row["learner"] == "gbt" else "best_exact_gain"
            demand(trace["basis"] == basis, "tie_basis")
            splits, tied = count(trace["splits"]), count(trace["tied_splits"])
            demand(count(trace["fits"]) > 0 and tied <= splits, "split_denominator")
            value = trace["tied_fraction"]
            demand((value is None if splits == 0 else near(fraction(value), tied/splits)),
                   "tied_fraction")

    def order(rule):
        values = sorted(((row[rule + "_balanced_accuracy"], i) for i, row in enumerate(rows)), reverse=True)
        return LEARNERS[values[0][1]], values[0][0] - values[1][0]

    old, gap = order("original")
    new, new_gap = order("exact")
    effect = max(changes)
    reaches = effect > 0 and effect >= gap
    withhold = old != new or reaches or gap == 0 or new_gap == 0
    demand(summary["original_winner"] == old and summary["exact_winner"] == new
           and near(fraction(summary["original_margin"]), gap) and near(fraction(summary["exact_margin"]), new_gap)
           and near(fraction(summary["tie_effect"]), effect) and summary["winner_changed"] is (old != new)
           and summary["margin_narrowed"] is (new_gap < gap) and summary["tie_effect_at_least_gap"] is reaches
           and summary["withhold_decisive_winner"] is withhold, "tie_sensitivity")
    return dict(winner_changed=old != new, margin_narrowed=new_gap < gap,
                tie_effect_at_least_gap=reaches, withhold_decisive_winner=withhold)


def validate_bundles(value):
    """Accept the serialized BundleReport, LearnerBundles and SplitBundleReport forms."""
    if type(value) is dict and "folds" in value:
        demand(set(value) == {"scheme", "folds", "learners", "tie_sensitivity_summary"}
               and type(value["learners"]) is list, "split_schema")
        label(value["scheme"])
        folds = count(value["folds"])
        learners = validate_bundles(value["learners"])
        demand(all(item["displays"] == folds for item in learners), "split_fold_count")
        sensitivity = value["tie_sensitivity_summary"]
        if sensitivity is not None:
            demand(sensitivity["scheme"] == value["scheme"], "split_scheme")
            sensitivity = validate_sensitivity(sensitivity)
        return dict(scheme=value["scheme"], folds=folds, learners=learners,
                    tie_sensitivity_summary=sensitivity)
    if type(value) is list:
        demand([item["learner"] for item in value] == list(LEARNERS), "learner_roster")
        results = [validate_bundles(item) for item in value]
        # The five reports come from one fixed dictionary and the same display roster.
        common = ("fit_samples", "off_sample", "feature_count", "identifiability_band", "tied_universe")
        first = value[0]["report"]
        declarations = {}
        for item in value:
            report = item["report"]
            demand(len(report["displays"]) == len(first["displays"])
                   and all(report[key] == first[key] for key in common), "dictionary_mismatch")
            for bundle in report["exact_bundles"]:
                key = frozenset(bundle["members"])
                demand(declarations.setdefault(key, bundle) == bundle, "dictionary_mismatch")
        # A peer listed only by one learner may be selected by another.
        by_name, _, _ = feature_classes(list(declarations.values()), first["identifiability_band"],
                                        first["fit_samples"])
        demand(len(set(first["tied_universe"]).union(by_name)) <= first["feature_count"],
               "feature_denominator")
        return results
    if type(value) is dict and "learner" in value:
        demand(set(value) == {"learner", "importance_limit", "report"}
               and value["learner"] in LEARNERS, "learner_schema")
        limit = value["importance_limit"]
        if value["learner"] in ("rf", "gbt"):
            demand(count(limit) == TOP_WEIGHTED
                   and all(len(row["names"]) <= limit for row in value["report"]["displays"]),
                   "importance_limit")
        else:
            demand(limit is None, "importance_limit")
        return dict(learner=value["learner"], importance_limit=value["importance_limit"],
                    **validate_bundle_report(value["report"]))
    return validate_bundle_report(value)


def validate_members(bundle, fit_samples, quarantined=False):
    """The v1 count includes the representative. Interactions never identify a singleton."""
    representative = count(bundle["representative"])
    label(bundle["representative_name"])
    if "gate_audit" in bundle:
        demand(type(bundle["gate_audit"]) is dict, "invalid_gate_audit")
    members = bundle["members"]
    demand(type(members) is list, "invalid_members")
    ids = {count(m["feature_id"]) for m in members}
    demand(len(ids) == len(members) and all(type(m["exact_tie"]) is bool for m in members),
           "invalid_members")
    for m in members:
        if "name" in m:
            label(m["name"])
        if "complement" in m:
            demand(type(m["complement"]) is bool, "invalid_member_orientation")
        for key in ("agreement_on_fit", "jaccard_to_rep"):
            if key in m:
                fraction(m[key])
        if "hamming_on_fit" in m:
            differences = count(m["hamming_on_fit"])
            demand(differences <= fit_samples and m["exact_tie"] == (differences == 0),
                   "invalid_member_count")
            if "agreement_on_fit" in m:
                demand(fit_samples and near(m["agreement_on_fit"], 1 - differences / fit_samples),
                       "inconsistent_agreement")
    exact = sum(m["exact_tie"] for m in members)
    total = count(bundle["total_members"])
    demand(count(bundle["exact_tie_count"]) == exact, "exact_tie_count")
    if quarantined:
        demand(total == max(1, len(members)) and bundle.get("identifiable_single_locus", False) is False,
               "quarantine_disclosure")
        return
    if "total_gain" in bundle:
        nonnegative(bundle["total_gain"])
    kind = bundle["bundle_kind"]
    interaction = kind == "interaction_bundle"
    demand(total == (max(1, len(members)) if interaction else len(members)) and total > 0
           and count(bundle["near_tie_count"]) == len(members) - exact, "bundle_support")
    if not interaction:
        expected = "singleton" if total == 1 else "exact_tie_bundle" if exact > 1 else "near_tie_bundle"
        demand(kind == expected and any(m["feature_id"] == representative and m["exact_tie"] for m in members),
               "bundle_kind")
    unique = bundle["identifiable_single_locus"]
    demand(type(unique) is bool and (not unique or (fit_samples > 0 and kind == "singleton" and exact == total == 1
           and bundle.get("gate_audit", {}).get("interaction") is None)), "unsupported_singleton")


def validate_staged(report):
    """Check the dataset-level projection. No sample-level payload is needed."""
    demand(report["format"] == STAGED_FORMAT, "unsupported_staged_format")
    demand(report.keys() <= STAGED_FIELDS, "unexpected_schema")
    label(report["stage1_model_kind"])
    for key in ("stage1_complexity", "stage2_unique_patterns", "stage2_gated_candidates",
                "stage2_interaction_candidates"):
        count(report[key])
    for key in ("known_concept", "candidate_bundle", "quarantined"):
        demand(type(report[key]) is list and all(type(item) is dict for item in report[key]),
               "invalid_bucket")
    for concept in report["known_concept"]:
        count(concept["feature_id"])
        label(concept["name"])
        nonnegative(concept["importance"])
    test_n = count(report["test_samples"])
    all_n = count(report["fit_samples"]) + count(report["val_samples"]) + test_n
    counts = report["sample_bucket_counts_all"]
    test = report["sample_bucket_counts_test"]
    abstain = report["ambiguous_abstention"]
    for scope, values, n in (("all", counts, all_n), ("test", test, test_n)):
        demand(set(values) == set(BUCKETS) and sum(count(values[k]) for k in BUCKETS) == n,
               "bucket_denominator")
        demand(count(abstain["abstained_samples_" + scope]) == values["ambiguous_abstention"],
               "abstention_counts")
    demand(all(test[k] <= counts[k] for k in BUCKETS), "bucket_subset")
    guard = report["guardrail"]
    accepted = guard["accepted"]
    rollback = abstain["guardrail_rolled_back"]
    demand(type(accepted) is bool and type(rollback) is bool and not (accepted and rollback),
           "guardrail_disclosure")
    before, after = fraction(guard["stage1_val_recall"]), fraction(guard["stage2_val_recall"])
    demand(not accepted or after >= before, "recall_regression")
    for stage in ("stage1", "stage2"):
        for metric in ("bacc", "auroc"):
            key = stage + "_val_" + metric
            if key in guard and not (metric == "auroc" and guard[key] is None):
                fraction(guard[key])
        if stage + "_val_loss" in guard:
            nonnegative(guard[stage + "_val_loss"])
    trees = count(report["stage2_trees"])
    raw = count(guard["stage2_raw_trees"])
    demand(raw >= trees, "guardrail_tree_count")
    demand(accepted or not raw or rollback, "missing_rollback")
    demand(accepted or (trees == 0 and not report["candidate_bundle"] and counts["candidate_bundle"] == 0),
           "refused_update_retained")
    candidates = report["candidate_bundle"]
    demand(not counts["candidate_bundle"] or candidates, "missing_candidates")
    demand(not candidates or (trees and report["stage2_unique_patterns"]
                              and report["stage2_gated_candidates"]), "missing_candidate_support")
    demand(len({count(item["bundle_id"]) for item in candidates}) == len(candidates), "duplicate_bundle")
    for item in candidates:
        validate_members(item, report["fit_samples"])
    for item in report["quarantined"]:
        validate_members(item, report["fit_samples"], quarantined=True)
    demand(count(report["stage2_quarantined_patterns"]) == len(report["quarantined"]),
           "quarantine_count")
    return dict(format=STAGED_FORMAT, accepted=accepted, candidate_bundles=len(candidates),
                abstentions=test["ambiguous_abstention"], test_samples=test_n,
                full_update_gate="UNMEASURED")


def disclosures(document):
    if type(document) is list or {"exact_bundles", "learner", "folds"} & document.keys():
        return dict(bundle_report=validate_bundles(document))
    if "original_winner" in document:
        return dict(tie_sensitivity_summary=validate_sensitivity(document))
    if "report" in document:
        demand(document.keys() <= {"report", "samples", *COMPANIONS}
               and document.get("samples", []) == [], "aggregate_only")
        inner = document["report"]
        # The envelope carries a staged report; companions alone go directly or under their own key.
        demand(type(inner) is dict and "format" in inner
               and not (inner.keys() & document.keys() & COMPANIONS), "unexpected_schema")
        document = {**inner, **{k: document[k] for k in COMPANIONS if k in document}}
    summary = {}
    if "format" in document:
        summary["staged"] = validate_staged(document)
    else:
        demand(document and document.keys() <= COMPANIONS, "unexpected_schema")
    if "bundle_report" in document:
        summary["bundle_report"] = validate_bundles(document["bundle_report"])
    if "tie_sensitivity_summary" in document:
        demand("bundle_report" not in document or "folds" not in document["bundle_report"], "duplicate_sensitivity")
        summary["tie_sensitivity_summary"] = validate_sensitivity(document["tie_sensitivity_summary"])
    return summary


def check_aggregate_fields(value, *, root=False):
    """Only the staged envelope can carry an empty samples list. Release is evaluator-owned."""
    if type(value) is dict:
        demand("release" not in value and (root or "samples" not in value), "aggregate_only")
        for child in value.values():
            check_aggregate_fields(child)
    elif type(value) is list:
        for child in value:
            check_aggregate_fields(child)


def validate_external(document):
    """A well-formed aggregate disclosure still lacks the evaluator's fixed challenge evidence."""
    try:
        check_aggregate_fields(document, root=True)
        summary = disclosures(document)
        return dict(scope="aggregate_contract", contract_verdict="PASS", verdict="HOLD", failures=[],
                    report_sha256=digest(canonical(document)), disclosures=summary,
                    evidence_for_real_release="NONE")
    except (KeyError, TypeError, AttributeError, ValueError, RecursionError, OverflowError) as exc:
        reason = str(exc) if type(exc) is ValueError else "malformed_report"
        return dict(scope="aggregate_contract", contract_verdict="FAIL", verdict="FAIL", failures=[reason])
