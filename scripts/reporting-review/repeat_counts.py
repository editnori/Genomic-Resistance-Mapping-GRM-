"""Report repeat counts from aggregate totals and an optional anonymous table."""

import re
from typing import Iterable, Optional

_HEADER = "multiplicity,pair_count,conflicting_pair_count"
_NUMBER = r"(0|[1-9][0-9]{0,18})"
_ROW = re.compile(",".join([_NUMBER] * 3))


def _lines(source):
    try:
        for line in source:
            if not isinstance(line, str):
                raise ValueError("expected text lines")
            yield line.removesuffix("\n").removesuffix("\r")
    except (TypeError, UnicodeError):
        raise ValueError("invalid histogram text") from None


def _count_bins(source, pairs, conflicts, ceiling):
    lines = _lines(source)
    if next(lines, None) != _HEADER:
        raise ValueError("invalid histogram header")
    previous = total = flagged = repeated = records = 0
    for line in lines:
        match = _ROW.fullmatch(line)
        if not match:
            raise ValueError("invalid histogram row")
        multiplicity, count, hits = map(int, match.groups())
        if multiplicity <= previous or not count or hits > count:
            raise ValueError("invalid multiplicity bin")
        if multiplicity == 1 and hits:
            raise ValueError("singleton conflicts are impossible")
        previous = multiplicity
        total += count
        flagged += hits
        records += multiplicity * count
        if multiplicity >= 2:
            repeated += count
        if total > pairs or flagged > conflicts or records > ceiling:
            raise ValueError("histogram exceeds aggregate limits")
    if (total, flagged) != (pairs, conflicts):
        raise ValueError("histogram coverage mismatch")
    return repeated, records


def summarize_repeats(
    pairs: int, conflicts: int, record_ceiling: int,
    histogram: Optional[Iterable[str]] = None,
) -> dict:
    """Assume each pair has a record and each flagged pair needs at least two.

    The ceiling bounds excess records, each repeat using at least one.
    A table fixes both bounds. Without one, measured counts stay unknown.
    Rate bounds cover positive denominators only. If zero remains possible,
    the point rate is undefined even when every positive denominator gives 0.
    """
    if any(type(n) is not int for n in (pairs, conflicts, record_ceiling)):
        raise ValueError("aggregate counts must be integers")
    if pairs <= 0 or not 0 <= conflicts <= pairs or record_ceiling < pairs + conflicts:
        raise ValueError("inconsistent aggregate counts")

    low = conflicts
    high = min(pairs, record_ceiling - pairs)
    repeated = records = None
    if histogram is not None:
        repeated, records = _count_bins(histogram, pairs, conflicts, record_ceiling)
        low = high = repeated

    return {
        "pairs": pairs,
        "conflicts": conflicts,
        "record_ceiling": record_ceiling,
        "all_pair_rate": conflicts / pairs,
        "repeated_pairs_min": low,
        "repeated_pairs_max": high,
        "repeated_pairs": repeated,
        "retained_records": records,
        "repeat_conflict_rate": conflicts / low if low == high and low else None,
        "repeat_conflict_rate_min": conflicts / high if high else None,
        "repeat_conflict_rate_max": conflicts / max(1, low) if high else None,
    }
