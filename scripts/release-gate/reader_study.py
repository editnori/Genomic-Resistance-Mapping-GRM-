"""Exact design check on invented reader probabilities. No reader data are read."""

from fractions import Fraction
from math import comb

from scorecard_common import demand


def upper_terms(n, yes, no):
    """Binomial integer weights, descending from k=n. Divide by (yes+no)**n."""
    term = yes**n
    for k in range(n, -1, -1):
        yield k, term
        term = term * k * no // ((n - k + 1) * yes)


def cutoff(n, yes, no):
    """Smallest k with null upper tail <= 1/40, or n+1 if unattainable."""
    total = (yes + no)**n
    tail = 0
    for k, term in upper_terms(n, yes, no):
        tail += term
        if 40 * tail > total:
            return k + 1
    raise ValueError("invalid null probabilities")


def tail_weight(n, k, yes, no):
    tail = 0
    for j, term in upper_terms(n, yes, no):
        if j < k:
            break
        tail += term
    return tail


def reader_design():
    """Search all smaller designs. The guard cutoff jumps, so power need not increase."""
    # Complete pairs have 20% list-only and 5% report-only errors, and 80%
    # comprehension. Assign 2% missing pairs to report-only errors and no credit.
    b, h, guard, scale = 196, 69, 784, 1000
    neither_or_both = scale - b - h
    # Conditional on D discordant pairs, the test is one-sided McNemar
    # with null P(list-only | discordant) = 1/2. Cache the unnormalized
    # power for each D, then integrate over its binomial distribution.
    conditional = [0]
    earlier = Fraction(0)
    for n in range(1, 301):
        conditional.append(tail_weight(n, cutoff(n, 1, 1), b, h))
        paired = Fraction(sum(comb(n, d) * neither_or_both**(n - d) * mass
                              for d, mass in enumerate(conditional)), scale**n)
        # Lower endpoint of a two-sided 95% exact interval must reach 0.70.
        critical = cutoff(n, 7, 3)
        comprehension = Fraction(tail_weight(n, critical, guard, scale - guard), scale**n)
        lower = max(0, paired + comprehension - 1)
        if lower >= Fraction(9, 10):
            break
        earlier = max(earlier, lower)
    demand(n == 300 and critical == 226 and round(lower * 10000) == 9023
           and earlier < Fraction(9, 10), "reader design regression")
    return dict(status="PROPOSED_NO_READERS", planned_randomized=n, alpha_one_sided=.025,
                assumptions=dict(missing=.02, list_only=b/scale, report_only=h/scale,
                                 comprehension=guard/scale),
                guard_critical=critical, paired_power=float(paired), guard_power=float(comprehension),
                joint_power_lower=float(lower), joint_power_upper=float(min(paired, comprehension)),
                maximum_earlier_joint_lower=float(earlier))
