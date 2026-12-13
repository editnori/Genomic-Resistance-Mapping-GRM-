"""Shared, dependency-free arithmetic and canonical JSON for scorecard checks."""

import hashlib
import json
import math
from fractions import Fraction


def demand(ok, why):
    if not ok:
        raise ValueError(why)


def near(x, y, eps=1e-11):
    return math.isclose(float(x), float(y), rel_tol=0, abs_tol=eps)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, ensure_ascii=False, allow_nan=False,
                      separators=(",", ":")).encode("utf8")


def exact_sign(up, down):
    n = up + down
    return Fraction(sum(math.comb(n, i) for i in range(up, n + 1)), 2**n)


def performance(tp, fn, tn, fp):
    demand(all(type(v) is int and v >= 0 for v in (tp, fn, tn, fp)), "counts")
    demand(tp + fn > 0 and tn + fp > 0, "zero class")
    se = Fraction(tp, tp + fn)
    sp = Fraction(tn, tn + fp)
    return dict(tp=tp, fn=fn, tn=tn, fp=fp, recall=float(se), specificity=float(sp),
                false_alarm_rate=float(1 - sp), ba=float((se + sp) / 2))
