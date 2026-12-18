"""combiner.py: can a combination of the five learners recover the misses of their mean? The reading frozen in
FREEZE-COMBINE (docs/combiner-result.md).

    python3 -I combiner.py plan
    python3 -I combiner.py read REPORTS_DIR --first FIRST --second SECOND --out READING_DIR [--expect 274]
    python3 -I combiner.py write READING_DIR --reports REPORTS_DIR --out RECORD_DIR --sha256 SHA256
    python3 -I combiner.py print RECORD_DIR

FIRST is the learner overlap's record (reference/learner-overlap, its datasets.tsv) and SECOND its second pass's
(reference/learner-overlap/second-pass, its vote.tsv). The reports read are the ones the learner overlap pooled:
the five learners on the lineage split and 10 or more resistant genomes.

Three forms are read, and only these. The incumbent is the equal mean of the five stored held-out scores, called
when their math.fsum is 2.5 or more, as overlap_second.py calls it. The weighted mean has five non-negative weights
summing to one. The logistic combiner has an intercept and five coefficients on the five scores, with no
interaction term. Each arm is fitted per report and per stored outer fold on the genomes of the other folds, by
plain mean log loss, and applied to the held-out fold. Every form is called at 0.5. Nothing else enters a fit: no
catalogue call, lineage, species, year or country.

How a fold fit ends was ruled in R19 on 25 Nov 2026. The weighted mean starts from the equal weights and ends when a
full backtracking search finds no lower loss, which is its answer, or at its cap. The logistic combiner has no
penalty and ends at the first of convergence by its tolerance, its cap of Newton steps, or a step with no finite
solution, where the last finite iterate stands. A fold ended at a cap or with no finite step is counted, and its
report is marked for that arm. The count over every report decides; a second count without the arm's marked reports
is written beside it and decides nothing. A held-out score that is not finite stops the read.

R30 (26 Nov 2026) adds four rules. A score column with one value over a fold's fitting genomes is set aside, with a
coefficient of exactly 0, and score columns the same on every fitting genome are fitted as one column whose
coefficient they share in even parts; both are read on the stored values with ==. Of the maximum-likelihood fits,
that is the one whose five score coefficients have the least sum of squares, with the intercept free. Such a fold is
not marked; the record counts it. Any other fold whose first Newton step has no finite solution is not scored, and
gate 5 stops the read. A report is flagged when some learner gives every genome of a stored fold of two or more
genomes one score, and an arm is kept only if the rule keeps it over every report and over the reports not flagged.
Gate 1 holds the read to the freeze's 268 reports, and a report with one fold or a genome with no fold number stops
the read by name.

R37 (26 Nov 2026) gives the flag a second condition, for the logistic arm only. A fold's training share of resistant
genomes falls as the held-out fold's own share rises, so a score that follows the training share points the wrong
way for the held-out fold, and a fit gains from it only through a coefficient under 0. So a report is flagged for the
logistic arm when, in any fold, its logistic fit gives any of the five learners a coefficient under 0, read on the
stored value with < 0.0 and no tolerance. The logistic arm's third count leaves out a report with either condition,
the weighted arm's a report with R30's only. The read prints how many reports each condition flags and how many have
both, gate 5 names each report with a fold whose first Newton step has no finite solution, and the read and write
each print the sha256 of the reading.

R43 (26 Nov 2026) reads the logistic arm as descriptive only. Its counts, medians and intervals are written as
before, and its outcome and reading say "descriptive only" in each of its three counts, whatever its figures.
CAN_BE_KEPT, one line, names the one arm the rule can keep, the weighted mean; no option and no environment setting
changes it. Write stops on a reading made under other arms, and write and print stop on a rule row that gives the
logistic arm any other outcome or reading. R37's flag, its column, the logistic third count and the flags line stay
as counts, and decide nothing. Write does not fit again: it works each report's sign flag (R37's condition) and its
logistic mark out again from the logistic fold records it parses, and stops on a difference with a line naming the
report by species and antibiotic.

R46 (26 Nov 2026) adds a third condition, for both arms: a report is flagged when some learner gives SHARE_GENOMES
or more genomes of one stored fold that fold's training share as their score, read with == and no tolerance. The
share is worked as the release works it, by one division of two whole numbers: the report's resistant genomes
outside the fold over its genomes outside it. A flagged report leaves both arms' third counts, and the flags line
gives its count and how many of those R30's condition does not flag. Write takes the sha256 the read printed, as a
required option, and stops with one line, writing nothing, when the reading's bytes give another or the value is
not 64 hex characters; gates.txt carries that sha256, so SHA256SUMS binds the record to the reading. Write does not
work R30's flag or the third condition out again: the sha256 covers every edit. A fold record that lacks a key
write reads stops write with a line naming the report. Print reads SHA256SUMS first and stops with one line naming
the file when a listed file's bytes give another sha256, when a record file is not listed, or when the list is
missing.

R47 (17 Dec 2026) decouples gate 5 and gate 6 halting ONLY for the descriptive-only logistic arm when one or more of
a report's logistic folds end in no_finite_first_step. Such folds remain unscored (no fallback scores are invented),
the report is named in gate 5's fit-end audit and marked unscored_no_finite_first_step for the logistic arm alone,
and it is excluded from the logistic arm's descriptive pooled, rule and transition aggregates while exact
scored_reports and unscored_no_finite_first_step_reports counts are recorded in reading.json, gates.txt, rule.tsv
and pooled.tsv. The weighted mean's math, denominators, and gate 5/6 protection remain unchanged: any
no_finite_first_step, non-finite score, or unscored genome on the weighted mean, and any non-finite score or
unexpected unscored genome on the logistic arm not caused by no_finite_first_step, still hard-stop atomically.

`read` runs the learner overlap's checks through learner_overlap.read_reports, which drops every key named `id`
as a file is parsed, then gates 1 to 6, and writes reading.json: per report, counts only. `write` checks the
reading's sha256, runs gates 7 and 8 and writes datasets.tsv, pooled.tsv, rule.tsv, transitions.tsv, gates.txt and
SHA256SUMS. `print` checks the record against SHA256SUMS and prints the page's tables. A failed gate writes nothing
and exits 1.

Python 3.12, standard library only; run with -I.
"""

import argparse
import collections
import fractions
import hashlib
import json
import math
import os
import shutil
import statistics
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common  # noqa: E402
import learner_overlap as lo  # noqa: E402

CUTOFF = 0.5                    # every form: a score of 0.5 or more is a resistant call
FIVE = lo.FIVE
VOTE_SUM = 2.5                  # the incumbent's call: math.fsum of the five scores, as overlap_second.py makes it
FORMS = ("mean", "weighted", "logistic")
ARMS = ("weighted", "logistic")
CAN_BE_KEPT = ("weighted",)     # R43: the one arm the rule can keep; no option and no environment setting changes it
DESCRIPTIVE = "descriptive only"   # R43: the outcome and the reading of an arm the rule cannot keep, in each count
CLIP = 1e-4                     # log loss clips a score to [CLIP, 1 - CLIP] (src/cutoff.rs LOSS_CLIP)
MARGIN = common.MARGIN          # 0.02
W_CAP = 5000                    # the weighted fit: at most W_CAP projected gradient steps
ALPHA_FLOOR = 1e-20             # its backtracking search halves the step down to this before it finds no lower loss
L_CAP, L_TOL, L_STEP = 100, 1e-10, 1e-8   # the logistic fit: at most L_CAP Newton steps, to a gradient and a step under these
PIVOT = 1e-13                   # a Newton system with a pivot under this has no finite solution
ENDS = {"weighted": ("converged", "cap"), "logistic": ("converged", "cap", "no_finite_step")}
NO_FIRST_STEP = "no_finite_first_step"   # a fold whose first step has no finite solution: never scored; stops gate 5
                                         # for keepable arms (weighted) and marks descriptive-only logistic unscored (R30, R47)
COUNTS_OF_RULE = ("all", "without_marked", "without_flagged")
BESIDE = "decides nothing"
FLAG_FOLD = 2                   # a report is flagged when a learner gives every genome of a fold this size or more one score
SHARE_GENOMES = 2               # R46: or this many genomes or more of one fold that fold's training share as their score
FLAGS = {"weighted": ("one_score_fold", "training_share_fold"),    # the flags each arm's third count leaves out: R30's
         "logistic": ("one_score_fold", "coefficient_under_0",     # and R46's for both arms (R37, R46), the sign for
                      "training_share_fold")}                      # the logistic arm
FLAG_NAMES = ("one_score_fold", "coefficient_under_0", "training_share_fold")
HEX = "0123456789abcdef"        # R46: write's --sha256 is 64 of these, in either case
FROZEN_REPORTS = 268            # gate 1: the freeze's reports; the command line gives no way to change it
VME_RULE = ("the species-clustered interval of the median change in the very major error rate does not lie wholly "
            "above 0")
SUM_TOL = 1e-12                 # a fold's weights sum to 1 within this
MAX_LIST = 5                    # no list in a reading is longer than this, but the report list and the gate lines
MEASURES = ("balanced_accuracy", "recall", "specificity", "vme", "log_loss")
LOWER_BETTER = ("vme", "log_loss")
DECIMAL_LIMIT = 10              # a decimal cell under 10 in size has one digit before its point
READING = "reading.json"
RECORD_FILES = ("datasets.tsv", "pooled.tsv", "rule.tsv", "transitions.tsv", "gates.txt")
SUMS = "SHA256SUMS"
FOLD_KEYS = {"weighted": ("end",),                                 # R46: the keys of an arm's fold record that write
             "logistic": ("end", "columns_aside", "columns_shared", "coefficients_under_0")}   # reads
TRANSITIONS = ("recovered_1to4", "recovered_all5", "lost", "cleared", "new_wrong")
COUNTS = ("tp", "fn", "fp", "tn", "called")
DATASET_COLUMNS = (["species", "antibiotic", "genomes", "resistant", "susceptible", "mean_miss_by_1to4",
                    "mean_miss_by_all5"]
                   + [f"{f}_{c}" for f in FORMS for c in COUNTS + ("log_loss",)]
                   + [f"{a}_{t}" for a in ARMS for t in TRANSITIONS]
                   + [f"{a}_folds_{e}" for a in ARMS for e in ENDS[a]]
                   + ["logistic_folds_no_finite_first_step", "logistic_folds_aside_or_shared",
                      "logistic_folds_coefficient_under_0"]
                   + [f"{a}_marked" for a in ARMS] + ["logistic_unscored_no_finite_first_step"]
                   + list(FLAG_NAMES))
POOLED_COLUMNS = ["scope", "species", "arm", "measure", "datasets", "scored_reports",
                  "unscored_no_finite_first_step_reports", "median", "lo", "hi", "better", "worse", "same"]
RULE_COLUMNS = ["arm", "count", "decides", "datasets", "scored_reports", "unscored_no_finite_first_step_reports",
                "species", "median_gain", "gain_lo", "gain_hi", "vme_median", "vme_lo", "vme_hi",
                "gain_at_least_margin", "outcome", "reading"]
TRANSITION_COLUMNS = ["scope", "species", "arm", "datasets", "resistant", "mean_miss", "mean_miss_by_1to4",
                      "mean_miss_by_all5", "susceptible", "mean_wrong"] + list(TRANSITIONS)

Stop = lo.Stop
load_report = lo.load_report     # drops every key named `id` as the file is parsed


# ---- the forms -----------------------------------------------------------------------------------------------------

def is_call(score):
    return score >= CUTOFF


def mean_call(scores):
    """The incumbent: the five scores' math.fsum is 2.5 or more."""
    return math.fsum(scores) >= VOTE_SUM


def mean_score(scores):
    return math.fsum(scores) / len(scores)


def clipped(p):
    return min(max(p, CLIP), 1.0 - CLIP)


def log_loss(labels, probs):
    """Plain mean log loss, every score clipped to [CLIP, 1 - CLIP]."""
    return math.fsum(-math.log(clipped(p)) if t else -math.log(1.0 - clipped(p))
                     for t, p in zip(labels, probs)) / len(labels)


def groups_of(S, y, keep):
    """The genomes in `keep` as (scores, label, count): genomes with the same five scores and label are one term of
    the loss, so the fit is the same and faster."""
    return [(s, t, k) for (s, t), k in sorted(collections.Counter((S[i], y[i]) for i in keep).items())]


def project_simplex(v):
    """The point of the simplex (non-negative, summing to one) nearest v."""
    u = sorted(v, reverse=True)
    run, theta = 0.0, 0.0
    for j, x in enumerate(u, 1):
        run += x
        t = (run - 1.0) / j
        if x - t > 0:
            theta = t
    w = [max(x - theta, 0.0) for x in v]
    total = math.fsum(w)
    return [x / total for x in w]


def weighted_score(w, s):
    """The weighted mean, held inside the five scores' own range so that rounding cannot cross the bound."""
    return min(max(math.fsum(a * b for a, b in zip(w, s)), min(s)), max(s))


def weighted_loss_grad(w, groups):
    """Plain mean log loss of the weighted mean, clipped, and its gradient in the weights."""
    n = sum(k for _, _, k in groups)
    total, grad = 0.0, [0.0] * len(w)
    for s, t, k in groups:
        p = math.fsum(a * b for a, b in zip(w, s))
        c = clipped(p)
        total += k * (-math.log(c) if t else -math.log(1.0 - c))
        if CLIP < p < 1.0 - CLIP:
            d = k * (-1.0 / p if t else 1.0 / (1.0 - p))
            for j in range(len(w)):
                grad[j] += d * s[j]
    return total / n, [g / n for g in grad]


def start_weights():
    return [1.0 / len(FIVE)] * len(FIVE)


def lower(ft, f):
    """A trial point is taken only when its loss is lower."""
    return ft < f


def fit_weighted(groups):
    """Five non-negative weights summing to one, by plain log loss, clipped: projected gradient with a
    Barzilai-Borwein step from the equal weights. Each step searches back from its step size, halving it, for a point
    of lower loss. The fit ends when a full search finds none, and that point is its answer ("converged"), or at
    W_CAP steps, where it stands ("cap"). It only ever lowers the loss, so it ends no higher than the equal mean.
    Returns (weights, steps, end)."""
    w = start_weights()
    f, g = weighted_loss_grad(w, groups)
    alpha = 1.0
    for step in range(W_CAP):
        while True:
            trial = project_simplex([x - alpha * d for x, d in zip(w, g)])
            if trial == w or alpha < ALPHA_FLOOR:
                return w, step, "converged"
            ft, gt = weighted_loss_grad(trial, groups)
            if lower(ft, f):
                break
            alpha /= 2
        s_ = [a - b for a, b in zip(trial, w)]
        y_ = [a - b for a, b in zip(gt, g)]
        sy = math.fsum(a * b for a, b in zip(s_, y_))
        alpha = min(max(math.fsum(a * a for a in s_) / sy, 1e-10), 1e10) if sy > 0 else 1.0
        w, f, g = trial, ft, gt
    return w, W_CAP, "cap"


def sigmoid(z):
    if z >= 0:
        return 1.0 / (1.0 + math.exp(-z))
    e = math.exp(z)
    return e / (1.0 + e)


def logistic_score(beta, s):
    return sigmoid(beta[0] + math.fsum(b * x for b, x in zip(beta[1:], s)))


def logistic_nll(beta, groups):
    n = sum(k for _, _, k in groups)
    total = 0.0
    for s, t, k in groups:
        z = beta[0] + math.fsum(b * v for b, v in zip(beta[1:], s))
        total += k * ((max(z, 0.0) + math.log1p(math.exp(-abs(z)))) - (z if t else 0.0))
    return total / n


def finite(*values):
    return all(math.isfinite(v) for v in values)


def solve(H, g):
    """H d = g by Gaussian elimination with partial pivoting; None when a pivot is under PIVOT."""
    n = len(g)
    a = [row[:] + [g[i]] for i, row in enumerate(H)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < PIVOT:
            return None
        a[col], a[piv] = a[piv], a[col]
        for r in range(col + 1, n):
            m = a[r][col] / a[col][col]
            for c in range(col, n + 1):
                a[r][c] -= m * a[col][c]
    d = [0.0] * n
    for r in range(n - 1, -1, -1):
        d[r] = (a[r][n] - math.fsum(a[r][c] * d[c] for c in range(r + 1, n))) / a[r][r]
    return d


def column_sets(groups):
    """The score columns over the fitting genomes, read on the stored values with == and no tolerance: those with one
    value on every fitting genome, set aside, and the rest as sets of columns the same on every fitting genome, in
    order of their first column. A set of one is a column fitted as it is. Returns (aside, sets)."""
    cols = range(len(FIVE))
    aside = [j for j in cols if all(s[j] == groups[0][0][j] for s, _, _ in groups)]
    sets = []
    for j in cols:
        if j in aside or any(j in st for st in sets):
            continue
        sets.append([j] + [m for m in cols if m > j and m not in aside and all(s[m] == s[j] for s, _, _ in groups)])
    return aside, sets


def spread(coef, sets):
    """The intercept and five score coefficients from a fit on the columns left: a column set aside gets exactly 0.0,
    and each set of columns the same on every fitting genome shares its one coefficient in even parts."""
    beta = [coef[0]] + [0.0] * len(FIVE)
    for c, st in zip(coef[1:], sets):
        for j in st:
            beta[1 + j] = c / len(st)
    return beta


def failed_step(step):
    """How a fit ends at a step with no finite solution: at a later step the last finite iterate stands (R19 item 4);
    at the first there is none but zero, so the fold gets its own end, is not scored, and stops the read (R30)."""
    return NO_FIRST_STEP if step == 0 else "no_finite_step"


def fit_logistic(groups):
    """An intercept and five coefficients by maximum likelihood (plain log loss, no penalty), under R30: a score
    column with one value over the fitting genomes is set aside with a coefficient of exactly 0.0, and columns the
    same on every fitting genome are fitted as one column whose coefficient they share in even parts. Of the
    maximum-likelihood fits that is the one whose five score coefficients have the least sum of squares. On fitting
    genomes with neither case the fit is newton() on the five columns, as it was before R30. Returns (beta, steps,
    end)."""
    aside, sets = column_sets(groups)
    if not aside and all(len(st) == 1 for st in sets):
        return newton(groups, len(FIVE))
    keep = [st[0] for st in sets]
    coef, steps, end = newton([(tuple(s[j] for j in keep), t, k) for s, t, k in groups], len(keep))
    return spread(coef, sets), steps, end


def newton(groups, width):
    """An intercept and `width` coefficients by maximum likelihood (plain log loss, no penalty): Newton's method with
    step halving, from zero. It ends at the first of: convergence, when the mean gradient is under L_TOL and the last
    step under L_STEP times (1 + the largest coefficient) ("converged"); L_CAP Newton steps ("cap"); a step with no
    finite solution, where the last finite iterate stands ("no_finite_step"), or, at the first step, NO_FIRST_STEP.
    Under a step of 1e-12 the search takes the step whatever the loss. Returns (beta, steps, end)."""
    n = sum(k for _, _, k in groups)
    size = 1 + width
    beta = [0.0] * size
    nll = logistic_nll(beta, groups)
    for step in range(L_CAP):
        grad, H = [0.0] * size, [[0.0] * size for _ in range(size)]
        for s, t, k in groups:
            x = (1.0,) + tuple(s)
            p = sigmoid(math.fsum(b * v for b, v in zip(beta, x)))
            r, wgt = k * (p - (1.0 if t else 0.0)), k * p * (1.0 - p)
            for i in range(size):
                grad[i] += r * x[i]
                for j in range(i, size):
                    H[i][j] += wgt * x[i] * x[j]
        grad = [v / n for v in grad]
        for i in range(size):
            for j in range(i, size):
                H[i][j] /= n
                H[j][i] = H[i][j]
        d = solve(H, grad)
        if d is None or not finite(*d):
            return beta, step, failed_step(step)
        t_ = 1.0
        while True:
            trial = [b - t_ * v for b, v in zip(beta, d)]
            nt = logistic_nll(trial, groups) if finite(*trial) else math.inf
            if (finite(nt) and nt <= nll) or t_ < 1e-12:
                break
            t_ /= 2
        if not finite(nt, *trial):
            return beta, step, failed_step(step)
        moved = max(abs(t_ * v) for v in d)
        beta, nll = trial, nt
        if max(abs(v) for v in grad) <= L_TOL and moved <= L_STEP * (1.0 + max(abs(b) for b in beta)):
            return beta, step + 1, "converged"
    return beta, L_CAP, "cap"


def fit_and_score(arm):
    """The arm's fit and its score, looked up when called."""
    return (fit_weighted, weighted_score) if arm == "weighted" else (fit_logistic, logistic_score)


# ---- cross-fitting over the stored folds ---------------------------------------------------------------------------

def training_genomes(folds, f):
    """The genomes an arm is fitted on for outer fold f: those of every other fold."""
    return [i for i, g in enumerate(folds) if g != f]


def scored(end):
    """A fold's genomes are scored unless its first Newton step had no finite solution (R30): no fold is scored from
    coefficients that are all 0 because a step failed."""
    return end != NO_FIRST_STEP


def handed(groups):
    """The genomes inside the groups a fit is handed: each group counts its genomes."""
    return sum(k for _, _, k in groups)


def crossfit(arm, S, y, folds):
    """Each fold's genomes scored by the arm fitted on the other folds' genomes. Returns the scores and, per fold, its
    record: the genomes on the fold's training list (`listed`), the genomes inside the groups its fit was handed
    (`trained`), the genomes held out, how many are both listed and held out, the fit's steps and how it ended, how
    many held-out scores are not finite, for the weighted mean the smallest weight and the weights' sum, and for the
    logistic combiner the score columns set aside, the columns shared and how many of the five coefficients are under
    0. A logistic fold whose first Newton step had no finite solution is not scored: its genomes keep no score."""
    fit, score = fit_and_score(arm)
    out = [None] * len(y)
    records = []
    for f in sorted(set(folds)):
        train = training_genomes(folds, f)
        test = [i for i, g in enumerate(folds) if g == f]
        groups = groups_of(S, y, train)
        model, steps, end = fit(groups)
        if scored(end):
            for i in test:
                out[i] = score(model, S[i])
        rec = {"fold": f, "listed": len(train), "trained": handed(groups), "tested": len(test),
               "shared": len(set(train) & set(test)), "steps": steps, "end": end,
               "not_finite": sum(1 for i in test if out[i] is not None and not finite(out[i]))}
        if arm == "weighted":
            rec["weight_min"], rec["weight_sum"] = min(model), math.fsum(model)
        else:
            aside, sets = column_sets(groups)
            rec["columns_aside"], rec["columns_shared"] = len(aside), sum(len(st) for st in sets if len(st) > 1)
            rec["coefficients_under_0"] = negatives(model)
        records.append(rec)
    return out, records


def negatives(beta):
    """How many of the five score coefficients are under 0, read on the stored values with < 0.0 and no tolerance
    (R37). The intercept is not one of the five, and a coefficient of exactly 0, as a column set aside has, is not
    under 0."""
    return sum(1 for b in beta[1:] if b < 0.0)


def under_0(rec):
    """A logistic fold fit that gives one of the five learners a coefficient under 0."""
    return rec.get("coefficients_under_0", 0) > 0


def coefficient_under_0(recs):
    """The report's second flag (R37), for the logistic arm only: in some fold, the logistic fit gives one of the five
    learners a coefficient under 0. A fold's training share of resistant genomes falls as the held-out fold's own
    share rises, so a score that follows the training share points the wrong way for the held-out fold, and a fit
    can gain from it only through such a coefficient."""
    return any(under_0(r) for r in recs)


def under_0_folds(recs):
    """The logistic fold fits behind the second flag: those that give a learner a coefficient under 0."""
    return sum(1 for r in recs if under_0(r))


def marked(recs):
    """A report is marked for an arm when a fold fit of that arm ended at its cap or with no finite step. A column set
    aside or shared does not mark it: that fold has a maximum-likelihood answer (R30)."""
    return any(r["end"] != "converged" for r in recs)


def unscored_from_folds(recs):
    """Whether a report's fold records hold at least one fold whose first step had no finite solution (R47)."""
    return any(r["end"] == NO_FIRST_STEP for r in recs)


def aside_or_shared(rec):
    """A logistic fold fit with a score column set aside or shared."""
    return rec.get("columns_aside", 0) > 0 or rec.get("columns_shared", 0) > 0


def fold_ok(rec, genomes):
    """Gate 2 on one fold's fit: the genomes inside the groups its fit was handed add up to its training list, no
    held-out genome is on that list, and the list and the held-out genomes add up to the report."""
    return rec["trained"] == rec["listed"] and rec["shared"] == 0 and rec["listed"] + rec["tested"] == genomes


def one_score_fold(S, folds):
    """The report's flag (R30 item 3): some learner's stored scores are one value, by ==, over every genome of some
    stored fold of FLAG_FOLD or more genomes."""
    by = collections.defaultdict(list)
    for s, f in zip(S, folds):
        by[f].append(s)
    return any(len(ss) >= FLAG_FOLD and any(all(s[j] == ss[0][j] for s in ss) for j in range(len(FIVE)))
               for ss in by.values())


def training_share(labels, folds, f):
    """Fold f's training share of resistant genomes as the release works it (src/learn/mod.rs, train_prevalence): the
    report's resistant genomes outside fold f over its genomes outside it, one division of two whole numbers, which
    Python rounds once, as the release's f64 division does. None when no genome lies outside the fold."""
    outside = [t for t, g in zip(labels, folds) if g != f]
    return sum(1 for t in outside if t) / len(outside) if outside else None


def training_share_fold(S, labels, folds):
    """The report's third flag (R46), for both arms: some learner gives SHARE_GENOMES or more genomes of one stored
    fold that fold's training share as their score, read with == and no tolerance. A boosted model with no tree, or
    a lasso with no weight, scores every genome of its fold at that share."""
    by = collections.defaultdict(list)
    for s, f in zip(S, folds):
        by[f].append(s)
    for f, ss in by.items():
        share = training_share(labels, folds, f)
        if share is not None and any(sum(1 for s in ss if s[j] == share) >= SHARE_GENOMES for j in range(len(FIVE))):
            return True
    return False


def fold_number(g):
    """A genome's stored fold is a whole number."""
    return isinstance(g, int) and not isinstance(g, bool)


def enough_folds(folds):
    """Two folds or more: each fold then has other folds' genomes to fit on."""
    return len(set(folds)) >= 2


def fold_stop(folds):
    """Why a report's stored folds cannot be cross-fitted, or None: a genome with no fold number, or one fold only."""
    if not all(fold_number(g) for g in folds):
        return "a genome with no fold number"
    if not enough_folds(folds):
        return "one fold, so no fold has other folds' genomes to fit on"
    return None


# ---- counts --------------------------------------------------------------------------------------------------------

def confusion(labels, calls):
    """Counts at the cutoff over the genomes given a call; `called` is how many were given one."""
    c = {"tp": 0, "fn": 0, "fp": 0, "tn": 0, "called": 0}
    for t, k in zip(labels, calls):
        if k is None:
            continue
        c["called"] += 1
        c[("tp" if k else "fn") if t else ("fp" if k else "tn")] += 1
    return c


def coverage(c, genomes):
    """The share of a report's genomes given a call: never written as, or in place of, an accuracy."""
    return fractions.Fraction(c["called"], genomes)


def transitions(labels, mean_calls, arm_calls, called_by):
    """How an arm's calls part from the incumbent's. Resistant genomes the incumbent misses that the arm calls, where
    1 to 4 of the five call them and where none does; resistant genomes it calls that the arm misses; susceptible
    genomes it calls resistant that the arm does not; susceptible genomes the arm newly calls resistant."""
    out = {t: 0 for t in TRANSITIONS}
    for t, m, a, k in zip(labels, mean_calls, arm_calls, called_by):
        if a is None:
            continue
        if t and not m and a:
            out["recovered_all5" if k == 0 else "recovered_1to4"] += 1
        elif t and m and not a:
            out["lost"] += 1
        elif not t and m and not a:
            out["cleared"] += 1
        elif not t and not m and a:
            out["new_wrong"] += 1
    return out


def form_uncovered(form, labels, calls, folds, fold_recs, logistic_unscored):
    """Gate 6 coverage check for one form on one report: True when a genome that should be called is given no call.
    Under R47, for the descriptive-only logistic arm on a report marked unscored_no_finite_first_step, genomes in
    folds ending in NO_FIRST_STEP are legitimately unscored; every genome in any other fold must still be called, and
    no NO_FIRST_STEP fold may be scored."""
    if form == "logistic" and not can_be_kept("logistic") and logistic_unscored:
        skip = {r["fold"] for r in fold_recs if r["end"] == NO_FIRST_STEP}
        if any(calls[i] is not None for i, g in enumerate(folds) if g in skip):
            return True
        scored_idx = [i for i, g in enumerate(folds) if g not in skip]
        if not scored_idx:
            return False
        c = confusion([labels[i] for i in scored_idx], [calls[i] for i in scored_idx])
        return coverage(c, len(scored_idx)) != 1
    return coverage(confusion(labels, calls), len(labels)) != 1


def report_counts(labels, S, folds):
    """Every count of one report, and its gate counts."""
    n = len(labels)
    called_by = [sum(1 for x in s if is_call(x)) for s in S]
    mean_calls = [mean_call(s) for s in S]
    probs = {"mean": [mean_score(s) for s in S]}
    calls = {"mean": mean_calls}
    gate = {"leaky": 0, "bound_called": 0, "bound_missed": 0, "bad_weights": 0, "uncovered": 0, "not_finite": 0,
            "ends": {a: {e: 0 for e in ENDS[a]} for a in ARMS}, "fits": {a: 0 for a in ARMS},
            "marked": {a: 0 for a in ARMS}, "no_first_step": 0, "blocking_no_first_step": 0, "aside_or_shared": 0}
    row = {"genomes": n, "resistant": sum(labels), "susceptible": n - sum(labels),
           "mean_miss_by_1to4": sum(1 for t, m, k in zip(labels, mean_calls, called_by) if t and not m and k > 0),
           "mean_miss_by_all5": sum(1 for t, m, k in zip(labels, mean_calls, called_by) if t and not m and k == 0),
           "one_score_fold": one_score_fold(S, folds), "training_share_fold": training_share_fold(S, labels, folds)}
    for arm in ARMS:
        p, recs = crossfit(arm, S, labels, folds)
        probs[arm], calls[arm] = p, [None if x is None else is_call(x) for x in p]
        for r in recs:
            gate["fits"][arm] += 1
            gate["leaky"] += not fold_ok(r, n)
            if r["end"] == NO_FIRST_STEP:
                if can_be_kept(arm):
                    gate["blocking_no_first_step"] += 1
                else:
                    gate["no_first_step"] += 1
            else:
                gate["ends"][arm][r["end"]] += 1
            gate["not_finite"] += r["not_finite"]
            if arm == "weighted":
                gate["bad_weights"] += r["weight_min"] < 0 or abs(r["weight_sum"] - 1.0) > SUM_TOL
            else:
                gate["aside_or_shared"] += aside_or_shared(r)
        row[f"{arm}_folds"] = recs
        row[f"{arm}_marked"] = marked(recs)
        gate["marked"][arm] += row[f"{arm}_marked"]
    row["coefficient_under_0"] = coefficient_under_0(row["logistic_folds"])
    logistic_unscored = unscored_from_folds(row["logistic_folds"])
    row["logistic_unscored_no_finite_first_step"] = logistic_unscored
    for k, a in zip(called_by, calls["weighted"]):
        gate["bound_called"] += k == 0 and a is True
        gate["bound_missed"] += k == len(FIVE) and a is False
    for form in FORMS:
        fold_recs = row[f"{form}_folds"] if form in ARMS else None
        if form_uncovered(form, labels, calls[form], folds, fold_recs, logistic_unscored):
            gate["uncovered"] += 1
        if form == "logistic" and not can_be_kept("logistic") and logistic_unscored:
            row[form] = {"tp": 0, "fn": 0, "fp": 0, "tn": 0, "called": 0, "log_loss": None}
        else:
            c = confusion(labels, calls[form])
            given = [(t, x) for t, x in zip(labels, probs[form]) if x is not None]
            c["log_loss"] = log_loss([t for t, _ in given], [x for _, x in given]) if given else None
            row[form] = c
    for arm in ARMS:
        if arm == "logistic" and not can_be_kept("logistic") and logistic_unscored:
            row[f"{arm}_transitions"] = {t: 0 for t in TRANSITIONS}
        else:
            row[f"{arm}_transitions"] = transitions(labels, mean_calls, calls[arm], called_by)
    return row, gate


# ---- measures from counts ------------------------------------------------------------------------------------------

def measure(c, name):
    """A measure of one form on one report, worked from its counts; log loss is stored as computed."""
    if name == "log_loss":
        return float(c["log_loss"])
    tp, fn, fp, tn = (int(c[k]) for k in ("tp", "fn", "fp", "tn"))
    recall, spec = fractions.Fraction(tp, tp + fn), fractions.Fraction(tn, tn + fp)
    return float({"balanced_accuracy": (recall + spec) / 2, "recall": recall, "specificity": spec,
                  "vme": fractions.Fraction(fn, tp + fn)}[name])


def form_counts(row, form):
    return {k: row[f"{form}_{k}"] for k in COUNTS + ("log_loss",)}


def difference(row, arm, name):
    """The arm's measure less the incumbent's, on one report, at 12 decimals."""
    return common.r12(measure(form_counts(row, arm), name) - measure(form_counts(row, "mean"), name))


def interval(by_species, name):
    """The species-clustered 95% interval of the median: resamples of species, seeded by the row's own name."""
    return common.species_interval(by_species, name)


def side(d, name):
    """'better', 'worse' or 'same' for the arm, at the margin."""
    if name in LOWER_BETTER:
        d = -d
    return "better" if d >= MARGIN else ("worse" if d <= -MARGIN else "same")


def unscored_no_first_step(row, arm):
    """R47: for a descriptive-only arm, a report marked unscored_no_finite_first_step is excluded from its descriptive
    aggregates. An arm the rule can keep is never excluded."""
    return not can_be_kept(arm) and row.get(f"{arm}_unscored_no_finite_first_step") == "yes"


def scored_for_arm(rows, arm):
    """The reports scored for `arm`: every report for an arm the rule can keep, and for a descriptive-only arm those
    not marked unscored_no_finite_first_step under R47."""
    return [r for r in rows if not unscored_no_first_step(r, arm)]


def pooled_row(rows, arm, name, scope, species="", unscored=None):
    scored_rows = scored_for_arm(rows, arm)
    if unscored is None:
        unscored = len(rows) - len(scored_rows)
    if not scored_rows:
        return {"scope": scope, "species": species, "arm": arm, "measure": name, "datasets": 0, "scored_reports": 0,
                "unscored_no_finite_first_step_reports": unscored, "median": None, "lo": None, "hi": None,
                "better": 0, "worse": 0, "same": 0}
    diffs = [difference(r, arm, name) for r in scored_rows]
    out = {"scope": scope, "species": species, "arm": arm, "measure": name, "datasets": len(scored_rows),
           "scored_reports": len(scored_rows), "unscored_no_finite_first_step_reports": unscored,
           "median": common.r12(statistics.median(diffs)), "lo": None, "hi": None}
    if scope == "all":
        by = collections.defaultdict(list)
        for r, d in zip(scored_rows, diffs):
            by[r["species"]].append(d)
        out["lo"], out["hi"] = interval(dict(by), f"combiner|{arm}|{name}")
    for k in ("better", "worse", "same"):
        out[k] = sum(1 for d in diffs if side(d, name) == k)
    return out


def keep(median_gain, gain_lo, vme_lo):
    """FREEZE-COMBINE's rule: kept only if the median gain in balanced accuracy is at least the margin, its interval
    lies wholly above 0, and the very major error rate is not higher on that interval, which R19 reads as: VME_RULE."""
    return (median_gain >= MARGIN and gain_lo is not None and gain_lo > 0
            and not (vme_lo is not None and vme_lo > 0))


def rule(rows, arm):
    scored_rows = scored_for_arm(rows, arm)
    unscored = len(rows) - len(scored_rows)
    if not scored_rows:
        return {"arm": arm, "datasets": 0, "scored_reports": 0, "unscored_no_finite_first_step_reports": unscored,
                "species": 0, "median_gain": None, "gain_lo": None, "gain_hi": None, "vme_median": None,
                "vme_lo": None, "vme_hi": None, "gain_at_least_margin": 0, "reading": "no difference shown"}
    ba = pooled_row(scored_rows, arm, "balanced_accuracy", "all", unscored=unscored)
    vme = pooled_row(scored_rows, arm, "vme", "all", unscored=unscored)
    return {"arm": arm, "datasets": len(scored_rows), "scored_reports": len(scored_rows),
            "unscored_no_finite_first_step_reports": unscored, "species": len({r["species"] for r in scored_rows}),
            "median_gain": ba["median"], "gain_lo": ba["lo"], "gain_hi": ba["hi"], "vme_median": vme["median"],
            "vme_lo": vme["lo"], "vme_hi": vme["hi"], "gain_at_least_margin": ba["better"],
            "reading": "kept" if keep(ba["median"], ba["lo"], vme["lo"]) else "no difference shown"}


# ---- the read ------------------------------------------------------------------------------------------------------

def d1_reports(first_record):
    """The reports the learner overlap pooled, by its own rule."""
    out = set()
    for r in lo.read_tsv(os.path.join(first_record, "datasets.tsv")):
        if lo.pooled_in(dict(r, learner_count=int(r["learner_count"]), resistant=int(r["resistant"]))):
            out.add((r["species"], r["antibiotic"]))
    return out


def same_reports(wanted, read_keys):
    return wanted == read_keys


def incumbent_agrees(row, vote):
    """The incumbent counted again equals the second pass's vote.tsv row."""
    c = row["mean"]
    return (vote is not None and int(vote["mean_miss"]) == c["fn"] and int(vote["mean_wrong"]) == c["fp"]
            and int(vote["mean_miss_by_1to4"]) == row["mean_miss_by_1to4"]
            and int(vote["mean_miss_by_all5"]) == row["mean_miss_by_all5"])


def ends_pass(not_finite, no_first_step, fits):
    """Gate 5: fold fits were made, no held-out score is not finite, and no fold fit of an arm the rule can keep
    (the weighted mean) had no finite first step (R30, R47)."""
    return not_finite == 0 and no_first_step == 0 and fits > 0


def held_to(read_count, expected):
    """Gate 1's count: the reports read are the ones it expects, the freeze's 268 on the command line."""
    return read_count == expected


def first_step_named(gate):
    """Gate 5 names a report by species and antibiotic when one of its logistic fold fits had no finite first Newton
    step, as the fold stops name theirs, so that the lead can rule on that report before any score is seen (R37)."""
    return gate["no_first_step"] > 0


def flag_counts(rows):
    """The reports flagged by R30's condition, by R37's, and by both: counts of reports only, with no score."""
    return (sum(1 for r in rows if r["one_score_fold"]), sum(1 for r in rows if r["coefficient_under_0"]),
            sum(1 for r in rows if r["one_score_fold"] and r["coefficient_under_0"]))


def share_counts(rows):
    """The reports flagged by R46's condition, and how many of those R30's does not flag: counts of reports only."""
    return (sum(1 for r in rows if r["training_share_fold"]),
            sum(1 for r in rows if r["training_share_fold"] and not r["one_score_fold"]))


def read(directory, first_record, second_record, expect=lo.EXPECT_FILES, reports=None):
    """The learner overlap's checks, then gates 1 to 6; return the reading or raise Stop. Gate 1 holds the read to
    `reports` reports, FROZEN_REPORTS when None; only a test passes its own count."""
    expected = FROZEN_REPORTS if reports is None else reports
    first = lo.read_reports(directory, expect)            # raises Stop on any of the learner overlap's checks
    wanted = d1_reports(first_record)
    used = {(d["species"], d["antibiotic"]) for d in first["datasets"]
            if lo.is_five(d) and d["resistant"] >= lo.MIN_RESISTANT}
    votes = {(r["species"], r["antibiotic"]): r for r in lo.read_tsv(os.path.join(second_record, "vote.tsv"))}
    total = collections.Counter()
    fits, ends, marks = collections.Counter(), collections.Counter(), collections.Counter()
    rows, differ, first_step, blocking_first_step = [], [], [], []
    for name in lo.report_files(directory):
        report = load_report(os.path.join(directory, name))
        key = (report.get("species"), report.get("antibiotic"))
        if key not in wanted or key not in used:
            continue
        split = lo.lineage_splits(report)[0]
        why = fold_stop(split["test_fold"])
        if why:
            raise Stop("\n".join(first["checks"] + [f"stop folds: {key[0]} with {key[1]}: {why}: STOP"]))
        entries = {lr["learner"]: lr["scores"] for lr in lo.learner_entries(split)}
        labels = [s.get("resistant") for s in report.get("samples") or []]
        S = [tuple(entries[n][i] for n in FIVE) for i in range(len(labels))]
        row, gate = report_counts(labels, S, split["test_fold"])
        del report, entries, S
        for k in ("leaky", "bound_called", "bound_missed", "bad_weights", "uncovered", "not_finite", "no_first_step",
                  "blocking_no_first_step", "aside_or_shared"):
            total[k] += gate[k]
        fits.update(gate["fits"])
        marks.update(gate["marked"])
        ends.update({(a, e): v for a in ARMS for e, v in gate["ends"][a].items()})
        if not incumbent_agrees(row, votes.get(key)):
            differ.append(f"{key[0]} with {key[1]}")
        if first_step_named(gate):
            first_step.append(f"{key[0]} with {key[1]}")
        if gate["blocking_no_first_step"] > 0:
            blocking_first_step.append(f"{key[0]} with {key[1]}")
        rows.append(dict(row, species=key[0], antibiotic=key[1]))
    keys = {(r["species"], r["antibiotic"]) for r in rows}
    lines = [
        f"gate 1 reports: {first['found']} files, the learner overlap's checks passed, {len(rows)} reports read, "
        f"{expected} expected, {len(wanted)} pooled in the first record, {len(wanted ^ keys)} in one and not the "
        f"other: " + ("pass" if same_reports(wanted, keys) and rows and held_to(len(rows), expected) else "STOP"),
        f"gate 2 cross-fitting: {sum(fits.values())} fold fits, {total['leaky']} whose fit was handed another count "
        f"of genomes than its training list, or whose training and held-out genomes overlap or do not add up to the "
        f"report: " + ("pass" if total["leaky"] == 0 and sum(fits.values()) > 0 else "STOP"),
        f"gate 3 incumbent: {len(rows)} reports, {len(differ)} whose mean-of-five counts differ from vote.tsv: "
        + ("pass" if not differ else "STOP"),
        f"gate 4 convex bound: {total['bound_called']} genomes all five miss that the weighted mean calls, "
        f"{total['bound_missed']} genomes all five call that it misses, {total['bad_weights']} folds whose weights "
        f"are negative or do not sum to 1: "
        + ("pass" if total["bound_called"] == total["bound_missed"] == total["bad_weights"] == 0 else "STOP"),
        f"gate 5 fit ends: {fits['weighted']} weighted fits, {ends['weighted', 'converged']} converged, "
        f"{ends['weighted', 'cap']} at the cap; {fits['logistic']} logistic fits, {ends['logistic', 'converged']} "
        f"converged, {ends['logistic', 'cap']} at the cap, {ends['logistic', 'no_finite_step']} at a later step with "
        f"no finite solution, {total['no_first_step']} whose first Newton step has no finite solution, "
        f"{total['aside_or_shared']} with a score column set aside or shared; {marks['weighted']} reports marked for "
        f"the weighted arm, {marks['logistic']} for the logistic arm; {total['not_finite']} held-out scores not "
        f"finite: " + ("pass" if ends_pass(total["not_finite"], total["blocking_no_first_step"], sum(fits.values())) else "STOP"),
        f"gate 6 cutoff: every form called at {CUTOFF}; {total['uncovered']} form and report pairs with a genome "
        f"given no call: " + ("pass" if total["uncovered"] == 0 and CUTOFF == 0.5 else "STOP"),
    ]
    lines += [f"  gate 3 differs: {d}" for d in sorted(differ)]
    lines += [f"  gate 5 no finite first step: {d}" for d in sorted(first_step)]
    lines += [f"  gate 5 weighted no finite first step: {d}" for d in sorted(blocking_first_step)]
    unscored_logistic = sum(1 for r in rows if r["logistic_unscored_no_finite_first_step"])
    report_counts_summary = {
        a: {"scored_reports": len(rows) - (0 if can_be_kept(a) else unscored_logistic),
            "unscored_no_finite_first_step_reports": 0 if can_be_kept(a) else unscored_logistic}
        for a in ARMS
    }
    lines.append(
        f"r47 audit: weighted scored_reports={report_counts_summary['weighted']['scored_reports']} "
        f"unscored_no_finite_first_step_reports={report_counts_summary['weighted']['unscored_no_finite_first_step_reports']}; "
        f"logistic scored_reports={report_counts_summary['logistic']['scored_reports']} "
        f"unscored_no_finite_first_step_reports={report_counts_summary['logistic']['unscored_no_finite_first_step_reports']}"
    )
    one_score, under, both = flag_counts(rows)
    share, share_only = share_counts(rows)
    lines.append(f"flags: {len(rows)} reports; {one_score} where a learner gives every genome of a fold one score, "
                 f"left out of both arms' third counts; {under} where a logistic fold fit gives a learner a coefficient "
                 f"under 0, left out of the logistic arm's; {both} with both; {share} where a learner gives "
                 f"{SHARE_GENOMES} or more genomes of a fold that fold's training share as their score, left out of "
                 f"both arms' third counts, {share_only} of them not flagged by R30's condition")
    if any("STOP" in line for line in lines):
        raise Stop("\n".join(first["checks"] + lines))
    return {"cutoff": CUTOFF, "forms": list(FORMS), "five": list(FIVE), "clip": CLIP, "margin": MARGIN,
            "counts_of_rule": list(COUNTS_OF_RULE), "flag_fold": FLAG_FOLD, "share_genomes": SHARE_GENOMES,
            "flags": {a: list(FLAGS[a]) for a in ARMS}, "can_be_kept": list(CAN_BE_KEPT),
            "report_counts": report_counts_summary, "first_checks": first["checks"], "checks": lines,
            "datasets": sorted(rows, key=lambda r: (r["species"], r["antibiotic"]))}


# ---- gates 7 and 8 -------------------------------------------------------------------------------------------------

def long_lists(reading):
    """Lists in the reading longer than MAX_LIST, but its report list and gate lines: a row per genome is one."""
    count = 0

    def walk(v):
        nonlocal count
        if isinstance(v, dict):
            for x in v.values():
                walk(x)
        elif isinstance(v, list):
            count += len(v) > MAX_LIST
            for x in v:
                walk(x)

    for k, v in reading.items():
        if k == "datasets":
            for r in v:
                walk(r)
        elif k not in ("checks", "first_checks"):
            walk(v)
    return count


def ids_of(directory):
    """The reports' genome ids, held in memory for gate 8 only; never printed or written."""
    ids = set()
    for name in lo.report_files(directory):
        with open(os.path.join(directory, name), encoding="utf-8") as f:
            for s in json.load(f).get("samples") or []:
                if isinstance(s.get("id"), str) and s["id"]:
                    ids.add(s["id"])
    return ids


def id_scan(paths, ids):
    """(files holding a genome id as a plain substring, id-shaped tokens and `id` or `samples` keys): counts only."""
    files, shapes = 0, 0
    for path in paths:
        with open(path, encoding="utf-8") as f:
            text = f.read()
        files += any(i in text for i in ids)
        shapes += len(lo.ID_SHAPE.findall(text)) + len(lo.BARRED_KEY.findall(text))
    return files, shapes


# ---- the record ----------------------------------------------------------------------------------------------------

def cell(x):
    """A decimal of the record at 12 places. Its size must stay under DECIMAL_LIMIT, so it has one digit before its
    point and cannot hold a genome id."""
    if x is None or x == "":
        return ""
    if abs(x) >= DECIMAL_LIMIT:
        raise Stop("gate 8 ids: a decimal of the record is 10 or more in size: STOP")
    return f"{common.r12(x):.12f}"


def dataset_row(r):
    out = {k: r[k] for k in ("species", "antibiotic", "genomes", "resistant", "susceptible", "mean_miss_by_1to4",
                             "mean_miss_by_all5")}
    for f in FORMS:
        for k in COUNTS:
            out[f"{f}_{k}"] = r[f][k]
        out[f"{f}_log_loss"] = cell(r[f]["log_loss"])
    for a in ARMS:
        for t in TRANSITIONS:
            out[f"{a}_{t}"] = r[f"{a}_transitions"][t]
        for e in ENDS[a]:
            out[f"{a}_folds_{e}"] = sum(1 for x in r[f"{a}_folds"] if x["end"] == e)
        out[f"{a}_marked"] = "yes" if r[f"{a}_marked"] else "no"
    out["logistic_folds_no_finite_first_step"] = sum(1 for x in r["logistic_folds"] if x["end"] == NO_FIRST_STEP)
    out["logistic_folds_aside_or_shared"] = sum(1 for x in r["logistic_folds"] if aside_or_shared(x))
    out["logistic_folds_coefficient_under_0"] = under_0_folds(r["logistic_folds"])
    out["logistic_unscored_no_finite_first_step"] = "yes" if r["logistic_unscored_no_finite_first_step"] else "no"
    for flag in FLAG_NAMES:
        out[flag] = "yes" if r[flag] else "no"
    return out


def scopes(rows):
    return [("all", "", rows)] + [("species", sp, [r for r in rows if r["species"] == sp])
                                  for sp in sorted({r["species"] for r in rows})]


def pooled_rows(rows):
    out = []
    for scope, sp, kept in scopes(rows):
        for arm in ARMS:
            for name in MEASURES:
                p = pooled_row(kept, arm, name, scope, sp)
                out.append(dict(p, median=cell(p["median"]), lo=cell(p["lo"]), hi=cell(p["hi"])))
    return out


def unmarked(rows, arm):
    return [r for r in rows if r[f"{arm}_marked"] != "yes"]


def unflagged(rows, arm):
    """The reports with none of the arm's flags (R37, R46): for the weighted arm, no learner gives every genome of a
    fold one score and none gives SHARE_GENOMES or more genomes of a fold its training share; for the logistic arm,
    those, and no logistic fold fit gives a learner a coefficient under 0."""
    return [r for r in rows if all(r[flag] != "yes" for flag in FLAGS[arm])]


def rule_counts(rows, arm):
    """The count over every report and the count without the arm's flagged reports, which both decide (R30 item 3,
    R37), and the count without the arm's marked reports, which stands beside them and decides nothing."""
    return [("all", rows, True), ("without_marked", unmarked(rows, arm), False),
            ("without_flagged", unflagged(rows, arm), True)]


def arm_reading(outcomes):
    """The arm's reading from the outcomes of the counts that decide: kept only if the rule keeps it over each."""
    return "kept" if outcomes and all(o == "kept" for o in outcomes) else "no difference shown"


def can_be_kept(arm):
    """R43: the rule can keep the weighted mean alone, as CAN_BE_KEPT names it."""
    return arm in CAN_BE_KEPT


def descriptive(r):
    """A rule row of an arm the rule cannot keep (R43): its reports, species, medians and intervals as the rule gives
    them, its outcome and its reading DESCRIPTIVE, and no count of it decides."""
    return dict(r, decides="no", outcome=DESCRIPTIVE, reading=DESCRIPTIVE)


def rule_rows(rows):
    """Per arm, a row for each count: its own outcome, and the arm's reading on the counts that decide. An arm the
    rule cannot keep reads DESCRIPTIVE in each count, whatever its figures (R43)."""
    out = []
    for arm in ARMS:
        found = [(count, decides, rule(kept, arm)) for count, kept, decides in rule_counts(rows, arm)]
        reading = arm_reading([r["reading"] for _, decides, r in found if decides])
        for count, decides, r in found:
            r.update(count=count, decides="yes" if decides else "no", outcome=r["reading"],
                     reading=reading if decides else BESIDE)
            r = r if can_be_kept(arm) else descriptive(r)
            out.append(dict(r, **{k: cell(r[k]) for k in ("median_gain", "gain_lo", "gain_hi", "vme_median",
                                                          "vme_lo", "vme_hi")}))
    return out


def not_descriptive(rules):
    """The arms the rule cannot keep whose rule rows give an outcome or a reading other than DESCRIPTIVE (R43)."""
    return sorted({r["arm"] for r in rules
                   if not can_be_kept(r["arm"]) and (r["outcome"], r["reading"]) != (DESCRIPTIVE, DESCRIPTIVE)})


def descriptive_stop(arms, where):
    """The stop line for rule rows that give an arm the rule cannot keep another outcome or reading: no figure."""
    return "\n".join(f"stop rule: the {arm} arm has an outcome or a reading other than {DESCRIPTIVE} in {where}: STOP"
                     for arm in arms)


def transition_rows(rows):
    out = []
    for scope, sp, kept in scopes(rows):
        for arm in ARMS:
            scored_kept = scored_for_arm(kept, arm)
            t = {"scope": scope, "species": sp, "arm": arm, "datasets": len(scored_kept)}
            for col, src in (("resistant", "resistant"), ("mean_miss", "mean_fn"),
                             ("mean_miss_by_1to4", "mean_miss_by_1to4"), ("mean_miss_by_all5", "mean_miss_by_all5"),
                             ("susceptible", "susceptible"), ("mean_wrong", "mean_fp")):
                t[col] = sum(int(r[src]) for r in scored_kept)
            for k in TRANSITIONS:
                t[k] = sum(int(r[f"{arm}_{k}"]) for r in scored_kept)
            out.append(t)
    return out


def arithmetic_holds(r):
    """An arm's resistant calls are the incumbent's, plus those it recovers, less those it loses; its susceptible
    genomes called resistant are the incumbent's, less those it clears, plus those it newly calls. Under R47, a
    report marked unscored_no_finite_first_step for a descriptive-only arm holds zero counts, zero transitions and
    no log loss for that arm."""
    for a in ARMS:
        if unscored_no_first_step(r, a):
            if (any(int(r[f"{a}_{k}"]) != 0 for k in COUNTS)
                    or any(int(r[f"{a}_{t}"]) != 0 for t in TRANSITIONS)
                    or r[f"{a}_log_loss"] != ""):
                return False
            continue
        if int(r[f"{a}_tp"]) != (int(r["mean_tp"]) + int(r[f"{a}_recovered_1to4"]) + int(r[f"{a}_recovered_all5"])
                                 - int(r[f"{a}_lost"])):
            return False
        if int(r[f"{a}_fp"]) != int(r["mean_fp"]) - int(r[f"{a}_cleared"]) + int(r[f"{a}_new_wrong"]):
            return False
    return True


def staged(out):
    lo.fresh_out(out)
    return tempfile.mkdtemp(prefix=".combiner-", dir=os.path.dirname(os.path.abspath(out)))


def write_reading(reading, out, ids):
    lists = long_lists(reading)
    if lists:
        raise Stop(f"gate 7 rows: {lists} lists in the reading longer than {MAX_LIST}: STOP")
    tmp = staged(out)
    try:
        with open(os.path.join(tmp, READING), "w", encoding="utf-8") as f:
            json.dump(reading, f, indent=1, sort_keys=True)
            f.write("\n")
        files, shapes = id_scan([os.path.join(tmp, READING)], ids)
        if files or shapes:
            raise Stop(f"gate 8 ids: {files} files holding a genome id, {shapes} id-shaped tokens or barred keys in "
                       "the reading: STOP")
        lo.publish(tmp, out)
    finally:
        if os.path.isdir(tmp):
            shutil.rmtree(tmp)


def second_condition_written(reading):
    """The reading was made under R37: it names each arm's flags as this script does, and every report carries its
    second flag as yes or no and, on each logistic fold fit, how many of the five coefficients are under 0."""
    return (reading.get("flags") == {a: list(FLAGS[a]) for a in ARMS}
            and all(isinstance(d.get("coefficient_under_0"), bool)
                    and all(type(r.get("coefficients_under_0")) is int for r in d.get("logistic_folds") or [])
                    for d in reading.get("datasets") or []))


def kept_arms_written(reading):
    """The reading was made under R43: it names the arms the rule can keep as this script does, the weighted mean
    alone."""
    return reading.get("can_be_kept") == list(CAN_BE_KEPT)


def share_condition_written(reading):
    """The reading was made under R46: it gives the share condition's count of genomes as this script does, and every
    report carries its third flag as true or false. The flags each arm leaves out are checked with R37's."""
    return (reading.get("share_genomes") == SHARE_GENOMES
            and all(isinstance(d.get("training_share_fold"), bool) for d in reading.get("datasets") or []))


def r47_written(reading):
    """The reading was made under R47: it records scored_reports and unscored_no_finite_first_step_reports per arm,
    and every report carries logistic_unscored_no_finite_first_step as true or false."""
    datasets = reading.get("datasets") or []
    rc = reading.get("report_counts")
    if not isinstance(rc, dict) or set(rc) != set(ARMS):
        return False
    if not all(isinstance(d.get("logistic_unscored_no_finite_first_step"), bool) for d in datasets):
        return False
    for a in ARMS:
        entry = rc.get(a)
        if not isinstance(entry, dict):
            return False
        s, u = entry.get("scored_reports"), entry.get("unscored_no_finite_first_step_reports")
        if type(s) is not int or type(u) is not int:
            return False
        want_u = sum(1 for d in datasets if not can_be_kept(a) and d["logistic_unscored_no_finite_first_step"])
        if (s, u) != (len(datasets) - want_u, want_u):
            return False
    return True


def same_rules(reading):
    """The reading was made under this script's rules: its cutoff, forms, five learners and clip, the rule's three
    counts and the flag's fold size, R30's flag on every report, R46's, R37's flags, R43's arms that can be kept,
    and R47's report counts and unscored flag."""
    return ((reading.get("cutoff"), reading.get("forms"), reading.get("five"), reading.get("clip"),
             reading.get("counts_of_rule"), reading.get("flag_fold"))
            == (CUTOFF, list(FORMS), list(FIVE), CLIP, list(COUNTS_OF_RULE), FLAG_FOLD)
            and all(isinstance(d.get("one_score_fold"), bool) for d in reading.get("datasets") or [])
            and share_condition_written(reading)
            and second_condition_written(reading) and kept_arms_written(reading)
            and r47_written(reading))


def missing_fold_key(d):
    """The first key, by arm and in FOLD_KEYS' order, that one of a report's fold records lacks and write reads, as
    (arm, key), or None (R46). A report with no list of fold records for an arm lacks them all."""
    for arm in ARMS:
        recs = d.get(f"{arm}_folds")
        if not isinstance(recs, list) or not recs:
            return arm, None
        for key in FOLD_KEYS[arm]:
            if any(not isinstance(r, dict) or key not in r for r in recs):
                return arm, key
    return None


def fold_key_stop(d, missing):
    """The stop line for a report whose fold records lack a key write reads: it names the report by species and
    antibiotic, and gives no figure and no traceback."""
    arm, key = missing
    what = f"no {arm} fold records" if key is None else f"a {arm} fold record has no {key}"
    return f"stop fold records: {d.get('species')} with {d.get('antibiotic')}: {what}: STOP"


def fold_keys_missing(reading):
    """A stop line for each report whose fold records lack a key write reads."""
    return [fold_key_stop(d, missing) for d in reading.get("datasets") or [] for missing in [missing_fold_key(d)]
            if missing]


def worked_out(d):
    """What of a report's sign flag, logistic mark and R47 unscored flag, as the reading gives them, differs from
    what write works out again from the report's logistic fold records (R43, R47): none or more, by name."""
    recs = d.get("logistic_folds") or []
    given = (("its sign flag", d.get("coefficient_under_0"), coefficient_under_0(recs)),
             ("its logistic mark", d.get("logistic_marked"), marked(recs)),
             ("its unscored_no_finite_first_step flag", d.get("logistic_unscored_no_finite_first_step"),
              unscored_from_folds(recs)))
    return [what for what, as_read, found in given if as_read is not found]


def flags_stop(d, what):
    """The stop line for a report whose sign flag or logistic mark differs from its logistic fold records: it names
    the report by species and antibiotic, and gives no figure."""
    verb = "differ" if len(what) > 1 else "differs"
    return (f"stop flags: {d.get('species')} with {d.get('antibiotic')}: {' and '.join(what)} {verb} from its "
            "logistic fold records: STOP")


def flags_differ(reading):
    """A stop line for each report whose sign flag or logistic mark differs from its logistic fold records."""
    return [flags_stop(d, what) for d in reading.get("datasets") or [] for what in [worked_out(d)] if what]


def reading_sha256(raw):
    """The sha256 of a reading's bytes, as the read prints it for the reading it wrote and write for the one it read."""
    return hashlib.sha256(raw).hexdigest()


def sha256_form(given):
    """A sha256 as the read prints it: 64 hex characters, in either case (R46)."""
    return len(given) == 64 and all(ch in HEX for ch in given.lower())


def sha256_stop(given, digest):
    """Why write stops on the sha256 it was given, as one line with no figure, or None (R46): the value is not 64 hex
    characters, or the reading's bytes give another sha256."""
    if not sha256_form(given):
        return "stop sha256: the value given is not 64 hex characters: STOP"
    if given.lower() != digest:
        return f"stop sha256: {READING} is not the reading the read wrote: its bytes give another sha256: STOP"
    return None


def sha256_line(digest):
    """gates.txt's last line: the sha256 of the reading the record was written from, which SHA256SUMS then binds to
    the record (R46)."""
    return f"sha256 of {READING}: {digest}\n"


def write_record(reading_dir, reports_dir, out, sha256):
    """Gates 7 and 8 and the record. Write works the sha256 of the reading's bytes first and stops unless it is the
    one given (R46); the reading is parsed from those bytes. A fold record that lacks a key write reads stops it next,
    before the rules are checked, so that the stop names the report."""
    with open(os.path.join(reading_dir, READING), "rb") as f:
        raw = f.read()
    digest = reading_sha256(raw)
    why = sha256_stop(sha256, digest)
    if why:
        raise Stop(why)
    reading = json.loads(raw.decode("utf-8"))
    missing = fold_keys_missing(reading)
    if missing:
        raise Stop("\n".join(missing))
    if not same_rules(reading):
        raise Stop("the reading was made under other rules")
    differ = flags_differ(reading)
    if differ:
        raise Stop("\n".join(differ))
    rows = [dataset_row(r) for r in reading["datasets"]]
    bad = sum(1 for r in rows if not arithmetic_holds(r))
    species = len({r["species"] for r in rows})
    pooled, rules, trans = pooled_rows(rows), rule_rows(rows), transition_rows(rows)
    others = not_descriptive(rules)
    if others:
        raise Stop(descriptive_stop(others, "the rule rows"))
    lists = long_lists(reading)
    line7 = (f"gate 7 rows: {len(rows)} rows in datasets.tsv for {len(reading['datasets'])} reports, {len(pooled)} in "
             f"pooled.tsv for {1 + species} scopes, {lists} lists in the reading longer than {MAX_LIST}, {bad} reports "
             f"whose arm counts do not follow from the incumbent's and the transitions: "
             + ("pass" if len(rows) == len(reading["datasets"]) and len(pooled) == (1 + species) * len(ARMS) * len(
                 MEASURES) and lists == 0 and bad == 0 else "STOP"))
    if "STOP" in line7:
        raise Stop(line7)
    ids = ids_of(reports_dir)
    tmp = staged(out)
    try:
        lo.write_tsv(os.path.join(tmp, "datasets.tsv"), DATASET_COLUMNS, rows)
        lo.write_tsv(os.path.join(tmp, "pooled.tsv"), POOLED_COLUMNS, pooled)
        lo.write_tsv(os.path.join(tmp, "rule.tsv"), RULE_COLUMNS, rules)
        lo.write_tsv(os.path.join(tmp, "transitions.tsv"), TRANSITION_COLUMNS, trans)
        scanned = lo.files_under(reading_dir) + [os.path.join(tmp, n) for n in RECORD_FILES[:4]]
        files, shapes = id_scan(scanned, ids)
        line8 = (f"gate 8 ids: {len(scanned)} files scanned against {len(ids):,} genome ids, {files} holding one as "
                 f"a substring, {shapes} id-shaped tokens or barred keys: " + ("pass" if files == shapes == 0 else "STOP"))
        if "STOP" in line8:
            raise Stop(line8)
        with open(os.path.join(tmp, "gates.txt"), "w", encoding="utf-8") as f:
            f.write("\n".join(reading["first_checks"] + reading["checks"] + [line7, line8]) + "\n")
            f.write(f"rule: the very major error rate is not higher on that interval: {VME_RULE}\n")
            f.write("".join(f"reading {r['arm']}: {r['reading']}\n" for r in rules if r["count"] == "all"))
            f.write(sha256_line(digest))
        with open(os.path.join(tmp, SUMS), "w", encoding="utf-8") as f:
            for name in RECORD_FILES:
                f.write(f"{lo.sha256(os.path.join(tmp, name))}  {name}\n")
        if any(id_scan([os.path.join(tmp, "gates.txt"), os.path.join(tmp, SUMS)], ids)):
            raise Stop("gate 8 ids: gates.txt or SHA256SUMS holds a genome id or an id-shaped token: STOP")
        lo.publish(tmp, out)
    finally:
        if os.path.isdir(tmp):
            shutil.rmtree(tmp)
    return rows, rules, line7, line8, digest


# ---- the page's tables ---------------------------------------------------------------------------------------------

def dec(x, places):
    """A page figure: a record decimal rounded once, half to even, to the places the table shows."""
    if x is None or x == "":
        return "none"
    q = round(fractions.Fraction(x) * 10 ** places)
    sign = "-" if q < 0 else ""
    whole, part = divmod(abs(q), 10 ** places)
    return f"{sign}{whole:,}.{part:0{places}d}"


def listed_files(text):
    """SHA256SUMS' lines as {name: sha256}, or None when a line is not a sha256, two spaces and a record file's name,
    or names a file twice."""
    listed = {}
    for line in text.split("\n")[:-1] if text.endswith("\n") else text.split("\n"):
        digest, sep, name = line.partition("  ")
        if not sep or name not in RECORD_FILES or name in listed:
            return None
        listed[name] = digest
    return listed


def record_stop(record):
    """Why print stops before it reads the record, as one line naming the file, or None (R46): SHA256SUMS is
    missing or holds a line other than a record file's; a record file, or any other file of the record, is not
    listed; a listed file is missing; or a listed file's bytes give another sha256 than the list."""
    path = os.path.join(record, SUMS)
    if not os.path.isfile(path):
        return f"stop record: {SUMS} is missing: STOP"
    with open(path, encoding="utf-8") as f:
        listed = listed_files(f.read())
    if listed is None:
        return f"stop record: {SUMS} holds a line other than a sha256 and a record file's name: STOP"
    present = sorted(n for n in os.listdir(record) if n != SUMS)
    for name in list(RECORD_FILES) + [n for n in present if n not in RECORD_FILES]:
        if name not in listed:
            return f"stop record: {name} is not listed in {SUMS}: STOP"
    for name in RECORD_FILES:
        file = os.path.join(record, name)
        if not os.path.isfile(file):
            return f"stop record: {name} is listed in {SUMS} and missing: STOP"
        if lo.sha256(file) != listed[name]:
            return f"stop record: {name} gives another sha256 than {SUMS} lists: STOP"
    return None


def tables(record):
    why = record_stop(record)
    if why:
        raise Stop(why)
    rules = lo.read_tsv(os.path.join(record, "rule.tsv"))
    others = not_descriptive(rules)
    if others:
        raise Stop(descriptive_stop(others, "rule.tsv"))
    pooled = lo.read_tsv(os.path.join(record, "pooled.tsv"))
    trans = lo.read_tsv(os.path.join(record, "transitions.tsv"))
    c = lo.count
    return {
        "rule": ["| Arm | Count | Reports | Species | Median gain in balanced accuracy | Its interval | Median change "
                 "in the very major error rate | Its interval | Reports gaining 0.02 or more | Outcome | Reading |",
                 "|---|---|---:|---:|---:|---|---:|---|---:|---|---|"]
        + [f"| {r['arm']} | {r['count'].replace('_', ' ')} | {c(r['datasets'])} | {c(r['species'])} "
           f"| {dec(r['median_gain'], 4)} "
           f"| {dec(r['gain_lo'], 4)} to {dec(r['gain_hi'], 4)} | {dec(r['vme_median'], 4)} "
           f"| {dec(r['vme_lo'], 4)} to {dec(r['vme_hi'], 4)} | {c(r['gain_at_least_margin'])} | {r['outcome']} "
           f"| {r['reading']} |" for r in rules],
        "measures": ["| Arm | Measure | Reports | Median difference | Its interval | Better | Worse | Same |",
                     "|---|---|---:|---:|---|---:|---:|---:|"]
        + [f"| {p['arm']} | {p['measure']} | {c(p['datasets'])} | {dec(p['median'], 4)} | {dec(p['lo'], 4)} to "
           f"{dec(p['hi'], 4)} | {c(p['better'])} | {c(p['worse'])} | {c(p['same'])} |"
           for p in pooled if p["scope"] == "all"],
        "transitions": ["| Arm | Resistant the mean misses, 1 to 4 of the five call | Of those, the arm calls | "
                        "Resistant all five miss | Of those, the arm calls | Resistant the arm loses | Susceptible the "
                        "mean calls resistant | Of those, the arm clears | Susceptible the arm newly calls resistant |",
                        "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
        + [f"| {t['arm']} | {c(t['mean_miss_by_1to4'])} | {c(t['recovered_1to4'])} | {c(t['mean_miss_by_all5'])} "
           f"| {c(t['recovered_all5'])} | {c(t['lost'])} | {c(t['mean_wrong'])} | {c(t['cleared'])} "
           f"| {c(t['new_wrong'])} |" for t in trans if t["scope"] == "all"],
        "species": ["| Species | Arm | Reports | Median gain in balanced accuracy | Better | Worse | Same |",
                    "|---|---|---:|---:|---:|---:|---:|"]
        + [f"| *{p['species']}* | {p['arm']} | {c(p['datasets'])} | {dec(p['median'], 4)} | {c(p['better'])} "
           f"| {c(p['worse'])} | {c(p['same'])} |"
           for p in pooled if p["scope"] == "species" and p["measure"] == "balanced_accuracy"],
        "r47_audit": ["| Arm | Scored reports | Unscored (no finite first step) |",
                      "|---|---:|---:|"]
        + [f"| {r['arm']} | {c(r['scored_reports'])} | {c(r['unscored_no_finite_first_step_reports'])} |"
           for r in rules if r["count"] == "all"],
    }


# ---- the command line ----------------------------------------------------------------------------------------------

def plan():
    return {"cutoff": CUTOFF, "incumbent": "math.fsum(five scores) >= 2.5", "forms": list(FORMS), "arms": list(ARMS),
            "five": list(FIVE), "fit": "per report and stored outer fold, on the genomes of the other folds, by plain "
            "mean log loss", "clip": CLIP, "margin": MARGIN, "resamples": common.RESAMPLES,
            "interval_values": [common.LO_INDEX + 1, common.HI_INDEX + 1], "min_species": common.MIN_SPECIES,
            "weighted_fit": {"cap": W_CAP, "start": "equal weights", "ends": list(ENDS["weighted"]),
                             "step_floor": ALPHA_FLOOR, "weights_sum_within": SUM_TOL},
            "logistic_fit": {"cap": L_CAP, "gradient": L_TOL, "step": L_STEP, "pivot": PIVOT, "penalty": None,
                             "start": "zero", "ends": list(ENDS["logistic"]), "stops_the_read": NO_FIRST_STEP,
                             "one_score_column": "set aside, coefficient 0.0",
                             "columns_the_same": "fitted as one column, its coefficient shared in even parts"},
            "marked": "a report, for an arm, when a fold fit of that arm ended at its cap or with no finite step",
            "reports": FROZEN_REPORTS, "flag_fold": FLAG_FOLD,
            "flags": {a: list(FLAGS[a]) for a in ARMS},
            "coefficient_under_0": "a logistic fold fit gives one of the five learners a coefficient under 0.0, read "
            "with no tolerance; the intercept is not one of the five",
            "share_genomes": SHARE_GENOMES,
            "training_share_fold": "a learner gives SHARE_GENOMES or more genomes of one stored fold that fold's "
            "training share as their score, read with == and no tolerance; the share is the report's resistant "
            "genomes outside the fold over its genomes outside it, one division",
            "write_sha256": "write takes the sha256 the read printed and stops when the reading's bytes give another",
            "print_checks": SUMS,
            "counts": {"all": "decides", "without_marked": BESIDE, "without_flagged": "decides"},
            "can_be_kept": list(CAN_BE_KEPT), "descriptive_only": [a for a in ARMS if not can_be_kept(a)],
            "r47": {"descriptive_no_finite_first_step": "unscored_no_finite_first_step",
                    "weighted_no_finite_first_step": "stops_read"},
            "vme_rule": VME_RULE,
            "measures": list(MEASURES), "lower_better": list(LOWER_BETTER), "datasets_columns": DATASET_COLUMNS,
            "pooled_columns": POOLED_COLUMNS, "rule_columns": RULE_COLUMNS, "transition_columns": TRANSITION_COLUMNS}


def parser():
    """The command line's options. None sets gate 1's count or the arms the rule can keep."""
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("plan")
    r = sub.add_parser("read")
    r.add_argument("reports")
    r.add_argument("--first", required=True)
    r.add_argument("--second", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--expect", type=int, default=lo.EXPECT_FILES)
    w = sub.add_parser("write")
    w.add_argument("reading")
    w.add_argument("--reports", required=True)
    w.add_argument("--out", required=True)
    w.add_argument("--sha256", required=True)
    p = sub.add_parser("print")
    p.add_argument("record")
    return ap


def main(argv=None, reports=None):
    """The command line. `reports` is gate 1's count for a test's own SYNTHETIC set; no option sets it, so the
    command line always holds the read to FROZEN_REPORTS."""
    args = parser().parse_args(argv)
    try:
        if args.cmd == "plan":
            print(json.dumps(plan(), indent=1))
        elif args.cmd == "read":
            lo.fresh_out(args.out)
            reading = read(args.reports, args.first, args.second, args.expect, reports)
            write_reading(reading, args.out, ids_of(args.reports))
            with open(os.path.join(args.out, READING), "rb") as f:
                written = reading_sha256(f.read())
            print("\n".join(reading["first_checks"] + reading["checks"]))
            print(f"read: {len(reading['datasets'])} reports; wrote {READING}, sha256 {written}")
        elif args.cmd == "write":
            rows, rules, line7, line8, digest = write_record(args.reading, args.reports, args.out, args.sha256)
            print(f"write: read {READING}, sha256 {digest}")
            print(line7)
            print(line8)
            print(f"wrote datasets.tsv ({len(rows)} rows), pooled.tsv, rule.tsv, transitions.tsv, gates.txt, SHA256SUMS")
        else:
            for name, lines in tables(args.record).items():
                print(f"## {name}\n" + "\n".join(lines) + "\n")
    except Stop as e:
        print(str(e))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
