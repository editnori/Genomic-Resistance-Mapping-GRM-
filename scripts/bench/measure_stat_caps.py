"""Deterministic cap-accuracy measurement for McNemar and Clopper-Pearson.

Uses Python stdlib only (no external libraries, zero real data, zero IDs).
Measures:
1. Exact two-sided McNemar error (`mcnemar_exact_p`) at
   `m = MCNEMAR_MAX_DISCORDANT` (100,000) against an exact big-integer
   binomial sum over EVERY `k` in `0 .. m // 2` (50,001 values).
2. Clopper-Pearson 95% CI error (`clopper_pearson_ci`) at
   `n = CLOPPER_PEARSON_MAX_N` (10,000,000) against a 60-digit Decimal
   incomplete-beta reference across a documented grid covering boundaries,
   log-spaced counts, dense proportions, and the center around `n // 2`.

Run from the repository root:
    python3 -I -B scripts/bench/measure_stat_caps.py
"""

from __future__ import annotations

import argparse
import decimal
import json
import sys
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.bench.score import (
    CLOPPER_PEARSON_MAX_N,
    MCNEMAR_MAX_DISCORDANT,
    clopper_pearson_ci,
    mcnemar_exact_p,
)

# Exact even Bernoulli numbers B_2 .. B_24 as (k, numerator, denominator) for
# 70-digit Stirling series of ln(Gamma(m)).
_BERNOULLI_EVEN: tuple[tuple[int, int, int], ...] = (
    (2, 1, 6),
    (4, -1, 30),
    (6, 1, 42),
    (8, -1, 30),
    (10, 5, 66),
    (12, -691, 2730),
    (14, 7, 6),
    (16, -3617, 510),
    (18, 43867, 798),
    (20, -174611, 330),
    (22, 854513, 138),
    (24, -236364091, 2730),
)


def measure_mcnemar_exhaustive(m: int = MCNEMAR_MAX_DISCORDANT) -> dict[str, Any]:
    """Measure exact max absolute error of `mcnemar_exact_p(k, m - k)` over ALL k in 0..m//2."""
    half = m // 2
    comb_val = 1
    cum_sum = 0
    max_err = decimal.Decimal(0)
    max_k = 0
    max_got = 0.0
    max_ref = decimal.Decimal(0)

    with decimal.localcontext() as ctx:
        ctx.prec = 70
        two = decimal.Decimal(2)
        for k in range(half + 1):
            if k > 0:
                comb_val = comb_val * (m - k + 1) // k
            cum_sum += comb_val
            got = mcnemar_exact_p(k, m - k)
            bit_len = cum_sum.bit_length()
            if bit_len < (m - 1) - 1200:
                # Exact p < 2^-1200 (< 1e-360); mcnemar_exact_p underflows cleanly to 0.0.
                ref = decimal.Decimal(0)
            else:
                shift = max(0, bit_len - 260)
                top = cum_sum >> shift
                exp = shift - (m - 1)
                if exp >= 0:
                    ref = decimal.Decimal(top) * (two ** exp)
                else:
                    ref = decimal.Decimal(top) / decimal.Decimal(1 << (-exp))
                if ref > 1:
                    ref = decimal.Decimal(1)
            err = abs(decimal.Decimal(str(got)) - ref)
            if err > max_err:
                max_err = err
                max_k = k
                max_got = got
                max_ref = ref

    return {
        "m": m,
        "k_values_checked": half + 1,
        "max_abs_error": float(max_err),
        "max_abs_error_str": f"{max_err:.12e}",
        "max_abs_error_4sig": f"{max_err:.3e}",
        "worst_k": max_k,
        "got_at_worst_k": max_got,
        "exact_at_worst_k": f"{max_ref:.18f}",
    }


def _dec_pi(prec: int = 70) -> decimal.Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = prec + 10

        def _atan_inv(m: int) -> decimal.Decimal:
            m2 = m * m
            term = decimal.Decimal(1) / decimal.Decimal(m)
            total = term
            idx = 1
            while True:
                term = -term / m2
                add = term / (2 * idx + 1)
                if add == 0:
                    break
                total += add
                idx += 1
            return total

        pi = 4 * (4 * _atan_inv(5) - _atan_inv(239))
    return +pi


def _dec_lgamma_int(m: int, half_ln_2pi: decimal.Decimal) -> decimal.Decimal:
    if m <= 30:
        fact = 1
        for i in range(2, m):
            fact *= i
        return decimal.Decimal(fact).ln()
    x = decimal.Decimal(m)
    res = (x - decimal.Decimal("0.5")) * x.ln() - x + half_ln_2pi
    inv_x = decimal.Decimal(1) / x
    inv_x2 = inv_x * inv_x
    p = inv_x
    for k, num, den in _BERNOULLI_EVEN:
        res += (decimal.Decimal(num) / (decimal.Decimal(den) * decimal.Decimal(k * (k - 1)))) * p
        p *= inv_x2
    return res


def _dec_betacf(a: decimal.Decimal, b: decimal.Decimal, x: decimal.Decimal) -> decimal.Decimal:
    qab = a + b
    qap = a + 1
    qam = a - 1
    fpmin = decimal.Decimal("1e-60")
    eps = decimal.Decimal("1e-50")
    c = decimal.Decimal(1)
    d = 1 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = decimal.Decimal(1) / d
    h = d
    for m in range(1, 3000):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = decimal.Decimal(1) / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = decimal.Decimal(1) / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < eps:
            break
    return h


def _dec_reg_beta_and_pdf(
    x: decimal.Decimal,
    a_int: int,
    b_int: int,
    log_norm: decimal.Decimal,
) -> tuple[decimal.Decimal, decimal.Decimal]:
    if x <= 0:
        return decimal.Decimal(0), decimal.Decimal(0)
    if x >= 1:
        return decimal.Decimal(1), decimal.Decimal(0)
    a = decimal.Decimal(a_int)
    b = decimal.Decimal(b_int)
    ln_x = x.ln()
    ln_1mx = (1 - x).ln()
    ln_bt = log_norm + a * ln_x + b * ln_1mx
    bt = decimal.Decimal(0) if ln_bt < decimal.Decimal("-10000") else ln_bt.exp()
    if x < (a + 1) / (a + b + 2):
        cdf = bt * _dec_betacf(a, b, x) / a
    else:
        cdf = 1 - bt * _dec_betacf(b, a, 1 - x) / b
    ln_pdf = log_norm + (a - 1) * ln_x + (b - 1) * ln_1mx
    pdf = decimal.Decimal(0) if ln_pdf < decimal.Decimal("-10000") else ln_pdf.exp()
    return cdf, pdf


def _dec_beta_ppf(
    target: decimal.Decimal,
    a_int: int,
    b_int: int,
    init_guess: float,
    half_ln_2pi: decimal.Decimal,
) -> decimal.Decimal:
    log_norm = (
        _dec_lgamma_int(a_int + b_int, half_ln_2pi)
        - _dec_lgamma_int(a_int, half_ln_2pi)
        - _dec_lgamma_int(b_int, half_ln_2pi)
    )
    # Tight bracket around float solution, widened if needed, then safeguarded Newton
    x = decimal.Decimal(str(init_guess))
    if x <= 0:
        x = decimal.Decimal("1e-18")
    elif x >= 1:
        x = 1 - decimal.Decimal("1e-18")
    delta = decimal.Decimal("1e-6")
    lo = max(decimal.Decimal(0), x - delta)
    hi = min(decimal.Decimal(1), x + delta)
    while lo > 0 and _dec_reg_beta_and_pdf(lo, a_int, b_int, log_norm)[0] > target:
        delta *= 10
        lo = max(decimal.Decimal(0), x - delta)
    while hi < 1 and _dec_reg_beta_and_pdf(hi, a_int, b_int, log_norm)[0] < target:
        delta *= 10
        hi = min(decimal.Decimal(1), x + delta)
    for _ in range(80):
        cdf, pdf = _dec_reg_beta_and_pdf(x, a_int, b_int, log_norm)
        diff = cdf - target
        if diff < 0:
            lo = max(lo, x)
        else:
            hi = min(hi, x)
        if abs(diff) < decimal.Decimal("1e-45") or (hi - lo) < decimal.Decimal("1e-45"):
            break
        if pdf > 0:
            cand = x - diff / pdf
            if lo < cand < hi:
                x = cand
                continue
        x = (lo + hi) / 2
    return x


def clopper_pearson_grid(n: int = CLOPPER_PEARSON_MAX_N) -> list[int]:
    """Documented deterministic k-grid for Clopper-Pearson accuracy measurement."""
    pts: set[int] = {0, 1, 2, 3, 5, 10, 25, 50, 100, n // 2, n}
    # Log-spaced powers of 10 and 3x multiples on both tails
    v = 1
    while v <= n // 2:
        pts.add(v)
        pts.add(n - v)
        if 3 * v <= n // 2:
            pts.add(3 * v)
            pts.add(n - 3 * v)
        v *= 10
    # Dense 2% quantile grid across (0, n)
    for step in range(1, 50):
        k = (n * step) // 50
        pts.add(k)
    # Dense neighborhood around n // 2
    mid = n // 2
    for offset in (1, 2, 5, 10, 50, 100, 1_000, 10_000):
        if mid - offset >= 0:
            pts.add(mid - offset)
        if mid + offset <= n:
            pts.add(mid + offset)
    return sorted(k for k in pts if 0 <= k <= n)


def measure_clopper_pearson_grid(
    n: int = CLOPPER_PEARSON_MAX_N,
    grid: list[int] | None = None,
) -> dict[str, Any]:
    """Measure max absolute error of `clopper_pearson_ci(k, n)` vs 60-digit Decimal reference."""
    ks = clopper_pearson_grid(n) if grid is None else list(grid)
    max_err = decimal.Decimal(0)
    worst_k = 0
    worst_end = "lo"
    worst_got = 0.0
    worst_ref = decimal.Decimal(0)
    inversions = 0

    with decimal.localcontext() as ctx:
        ctx.prec = 60
        pi = _dec_pi(60)
        half_ln_2pi = (2 * pi).ln() / 2
        half_alpha = decimal.Decimal("0.025")
        one_minus_half = decimal.Decimal("0.975")

        for k in ks:
            got_lo, got_hi = clopper_pearson_ci(k, n)
            assert got_lo is not None and got_hi is not None
            est = k / n
            if not (got_lo <= est <= got_hi and got_lo <= got_hi):
                inversions += 1
            ref_lo = (
                decimal.Decimal(0)
                if k == 0
                else _dec_beta_ppf(half_alpha, k, n - k + 1, got_lo, half_ln_2pi)
            )
            ref_hi = (
                decimal.Decimal(1)
                if k == n
                else _dec_beta_ppf(one_minus_half, k + 1, n - k, got_hi, half_ln_2pi)
            )
            err_lo = abs(decimal.Decimal(str(got_lo)) - ref_lo)
            err_hi = abs(decimal.Decimal(str(got_hi)) - ref_hi)
            if err_lo > max_err:
                max_err = err_lo
                worst_k = k
                worst_end = "lo"
                worst_got = got_lo
                worst_ref = ref_lo
            if err_hi > max_err:
                max_err = err_hi
                worst_k = k
                worst_end = "hi"
                worst_got = got_hi
                worst_ref = ref_hi

    return {
        "n": n,
        "k_values_checked": len(ks),
        "bound_inversions": inversions,
        "max_abs_error": float(max_err),
        "max_abs_error_str": f"{max_err:.12e}",
        "max_abs_error_4sig": f"{max_err:.3e}",
        "worst_k": worst_k,
        "worst_end": worst_end,
        "got_at_worst_k": worst_got,
        "exact_at_worst_k": f"{worst_ref:.18f}",
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="measure_stat_caps.py",
        description="Measure exact max absolute errors at MCNEMAR_MAX_DISCORDANT and CLOPPER_PEARSON_MAX_N.",
    )
    ap.add_argument("--mcnemar-m", type=int, default=MCNEMAR_MAX_DISCORDANT)
    ap.add_argument("--cp-n", type=int, default=CLOPPER_PEARSON_MAX_N)
    ap.add_argument("--skip-cp", action="store_true")
    ap.add_argument("--skip-mcnemar", action="store_true")
    args = ap.parse_args(argv)

    report: dict[str, Any] = {}
    if not args.skip_mcnemar:
        report["mcnemar"] = measure_mcnemar_exhaustive(args.mcnemar_m)
    if not args.skip_cp:
        report["clopper_pearson"] = measure_clopper_pearson_grid(args.cp_n)
    print(json.dumps(report, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
