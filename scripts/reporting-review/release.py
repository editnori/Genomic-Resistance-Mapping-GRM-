"""Read the published revision 14 reporting aggregates."""
import json

_DIRECTORY = "reference/release-summary/rev14-274-20261112"


def _require(condition):
    if not condition:
        raise ValueError("inconsistent release counts")


def _unique(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError("duplicate release key")
        result[key] = value
    return result


def _invalid_constant(_):
    raise ValueError("invalid release number")


def _count(obj, key):
    value = obj[key]
    if type(value) is not int or value < 0:
        raise ValueError("invalid release count")
    return value


def _check_coverage(summary, uncertainty, path, reports, scored):
    """Reconcile the published breakdowns when included in the release."""
    species_counts = []
    for source, key in ((summary, "species"), (uncertainty, "species"),
                        (path, "species_rows")):
        if key in source:
            species_counts.append(_count(source, key))

    if "per_species" in summary:
        rows = summary["per_species"]
        _require(isinstance(rows, list))
        species_counts.append(len(rows))
        total = covered = 0
        for row in rows:
            datasets = _count(row, "datasets")
            lineage = _count(row, "with_lineage")
            _require(lineage <= datasets)
            total += datasets
            covered += lineage
        _require(total == reports and covered == scored)
    if species_counts:
        _require(len(set(species_counts)) == 1 and 0 < species_counts[0] <= reports)

    if "no_lineage" in summary:
        missing = summary["no_lineage"]
        _require(isinstance(missing, list) and len(missing) == reports - scored)

    species = path.get("species", {})
    _require(isinstance(species, dict))
    if "datasets_with_report" in species:
        _require(_count(species, "datasets_with_report") == reports)

    medians = uncertainty.get("medians", {})
    _require(isinstance(medians, dict))
    if "best:lineage" in medians:
        _require(_count(medians["best:lineage"], "n") == scored)


def read_release(root):
    """Return validated aggregate counts, or raise ValueError without input details.

    Portable excerpts may omit breakdowns. Only supplied coverage totals
    can be cross-checked against the required headline counts.
    """
    try:
        return _read(root / _DIRECTORY)
    except (OSError, KeyError, TypeError, ValueError, RecursionError):
        raise ValueError("invalid or inconsistent release aggregates") from None


def _read(directory):
    def load(name):
        return json.loads((directory / name).read_text(encoding="utf-8"),
                          object_pairs_hook=_unique, parse_constant=_invalid_constant)

    summary = load("summary.json")
    uncertainty = load("uncertainty.json")
    path = load("path.json")
    revision = _count(summary, "revision")
    reports = _count(summary, "datasets")
    _require(revision == 14 and reports > 0)
    for source in (uncertainty, path):
        _require(_count(source, "revision") == revision)
        _require(_count(source, "datasets") == reports)

    point = summary["error_bars_best_learner"]["lineage"]
    bars = uncertainty["error_bars"]
    _require(bars["vme_bar"] == 0.015 and bars["me_bar"] == 0.03)
    row = bars["rows"]["best:lineage"]
    scored = _count(row, "n")
    _require(0 < scored == _count(point, "n") == _count(summary["best"], "n_both") <= reports)
    _check_coverage(summary, uncertainty, path, reports, scored)
    passed = _count(row, "shown_to_meet_both")
    failed = _count(row, "shown_to_miss_one")
    undecided = _count(row, "not_decided")
    nominal = _count(row, "point_meets_both")
    _require(passed + failed + undecided == scored)
    _require(passed <= nominal == _count(point, "both") <= passed + undecided)
    hits, misses = [], []
    for metric, field in (("vme", "vme_le_1.5"), ("me", "me_le_3")):
        hit = _count(row, "point_meets_" + metric)
        miss = _count(row, "shown_to_miss_" + metric)
        _require(nominal <= hit == _count(point, field) <= scored - miss)
        hits.append(hit)
        misses.append(miss)
    _require(sum(hits) - nominal <= scored and max(misses) <= failed <= sum(misses))

    # Reports shown to miss both limits must also miss both at point estimates.
    # shown_to_miss_one counts the union, including reports missing both.
    vme, me = misses
    missed_both = vme + me - failed
    _require(missed_both <= scored - sum(hits) + nominal)

    funnel = path["funnel"]
    dropped = funnel["records_dropped_by_name"]
    excluded = _count(dropped, "total")
    _require(excluded == sum(_count(dropped, k) for k in
                             ("drug_class", "not_an_antibiotic", "name_not_resolved")))
    # docs/release-summary.md explains a further exclusion with no published
    # record count, so subtracting the two known exclusions gives only a ceiling.
    record_ceiling = (_count(funnel, "records") - excluded
                      - _count(funnel, "records_no_call_no_mic"))
    pairs = _count(funnel, "pairs")
    kinds = funnel["pair_kinds"]
    _require(set(kinds) == {"reported_resistant_or_susceptible", "label_from_mic",
                            "no_label", "intermediate_only", "conflict"})
    checks = path["checks"]["pairs"]
    _require(sum(_count(kinds, k) for k in kinds) == pairs)
    _require(0 < pairs and pairs + kinds["conflict"] <= record_ceiling)
    _require(_count(checks, "pairs") == pairs == _count(checks, "sum_of_five_kinds"))
    return dict(revision=revision, reports=reports, scored=scored, passed=passed,
                without_lineage=reports - scored, missed_both=missed_both,
                missed_vme_only=vme - missed_both, missed_me_only=me - missed_both,
                failed=failed, undecided=undecided, nominal=nominal, pairs=pairs,
                conflicts=kinds["conflict"], record_ceiling=record_ceiling)
