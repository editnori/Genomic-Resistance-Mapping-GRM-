# Release scorecard

This read-only audit checks published aggregates and artificial switchboard reports.
It uses Python 3.9 or newer and the standard library. It does no fitting, ranking,
data download, or record-level analysis. The only evidence it opens automatically
is the pinned subset of `reference/` in this checkout.

## Run

From the repository root on Windows or Linux, run any of these commands. An
absolute script path works from other directories.

```sh
python scripts/release-gate/scorecard_audit.py --check
python scripts/release-gate/scorecard_audit.py --aggregate
python scripts/release-gate/scorecard_audit.py --synthetic-gates
python scripts/release-gate/scorecard_audit.py --score-report report.json
python -m unittest discover -s tests/release_gate
```

With no arguments the script emits the full scorecard. Each mode uses sorted,
compact UTF-8 JSON and one final LF. Paths, dates, timing, and environment details
are absent from successful output. No output files are created by the script.

| Mode | Evidence and output |
| --- | --- |
| `--check` | Rebuilds the full output and compares its SHA-256, including the final LF, with the reviewed pin. Prints a short receipt. |
| `--aggregate` | Rechecks every pinned source and returns the table ledger, counts by invariant, historical comparisons, and missing evidence. |
| `--synthetic-gates` | Runs planted flaws, positive controls, all 22 additional probes, boundary cases, and the reader design. Needs no reference files. |
| `--score-report JSON` | Accepts a file path, inline JSON object, or `-` for stdin. Scores one switchboard submission or validates aggregate report disclosures. |

To exercise the scorer with the honest positive control, the following pipeline
passes exactly the submitted report between processes. The scorer reconstructs
the challenge independently.

```sh
python scripts/release-gate/scorecard_audit.py --synthetic-gates | python -c "import json,sys; print(json.dumps(json.load(sys.stdin)['synthetic_scorecard']['positive_control']))" | python scripts/release-gate/scorecard_audit.py --score-report -
```

## Decisions and exit status

**The release remains on HOLD.** A successful verification returns
`verdict: PASS` and `release: HOLD`. The first value applies only to the requested
audit or synthetic submission. A well-formed aggregate report earns
`contract_verdict: PASS` and stays at `verdict: HOLD` because it lacks the
evaluator-owned challenge evidence. A malformed or contradicted submission
returns `verdict: FAIL` with failure codes.

Exit **0** means verification succeeded, a synthetic submission passed, or an
aggregate contract was valid. Exit **1** rejects a submitted report. Exit **2**
indicates a usage error, unreadable input, pin mismatch, or failed audit
invariant. CLI errors omit local paths and the supplied input. A process
exit code cannot authorize a release. Each claim needs its
own evidence, and no weighted average can offset a failed gate.

The historical Stage 3 comparison worsened from 16 to 45 datasets below the
release reference out of 242, and from 15 to 41 out of 228 after excluding
intermediate records. The separate frozen Stage 1 comparison cannot establish
a historical repair. The same-pair annotation comparison remains
`UNMEASURED` with a null delta. Empty and masked estimates stay undefined.
There is no new release-population replay, external transport clearance, or
observed reader benefit.

## Aggregate checks

The archived replay has 57,773 checks across nine categories. An independent
support calculation adds 691 for **58,464 executed checks over 92 TSVs and
43,159 data rows**. Two stage markers are checked separately. Repeated checks
can use the same observations.

| Category | Checks | Evidence reconciled |
| --- | ---: | --- |
| Development | 487 | Paired partitions, class support, and regression counts |
| Stage 3 | 8 | Coverage, exact sign tails, reference margins, and exclusions |
| Learner overlap | 1,403 | Histograms, pooled margins, and frozen score summaries |
| Input arms | 26,129 | Missing scores, contrasts, sign tests, Holm adjustment, and decisions |
| Study split | 7,479 | Eligibility, fold partitions, fit margins, and paired contrasts |
| Support screen | 691 | Distinct site margins, deletions, concentration, and support |
| Outside study | 7,689 | Published digest links, denominators, pooled rates, and site deletions |
| Matched comparisons | 1,514 | Roster digests, exclusions, pair counts, bounds, and undefined estimates |
| Refit | 78 | Coverage, published medians, and overlapping categories |
| Tie rules | 12,986 | Reproduction flags, metric deltas, changed calls, winners, and gaps |

Seven tables have direct SHA-256 pins. Nine independently pinned checksum
manifests cover the rest. Four reference notes, the complete table ledger, and
the original summary hash are also checked. A uniformly CRLF-converted checkout
must restore the pinned LF bytes exactly. Mixed endings fail. Review any hash
change against the source before changing a pin. The machine-specific archive,
peer folders, and generated debate documents are unnecessary.

## Synthetic gates

Use `synthetic_scorecard.positive_control` as the exact JSON template. The
challenge owns the five displays, allowed names, fixed panel masks, budget
denominators, tie perturbations, and reference definitions. Submissions supply
their lists, decisions, disclosures, and claims. The scorer recomputes the
metrics. Unknown keys, duplicate JSON keys, nonfinite values, and substituting
booleans for counts fail. A missing denominator cannot earn clearance.

1. **Attribution and stability.** The exact set is `{I, L, R}` after orienting
   each trace to the off row. `N` is a separate near member. Disclose the full
   set or abstain with five empty displays. Arbitrary singletons, causal
   claims, and padding the set fail even with perfect prediction or overlap.
   The raw all-name Jaccard includes distractors. The tied-only exact-bundle
   Jaccard restricts to the prespecified tied universe. Also disclose all-name
   exact-bundle and tied-only raw scores. Across ten unordered pairs, one empty
   set scores zero and two empty sets are undefined. Show possible, defined,
   and both-empty counts. A global claim requires every pair defined and all
   three primary means (raw all-name, grouped all-name, and tied exact) strictly
   above 0.85. Near groups use complete linkage at 0.95 with sensitivity at
   0.90 and 0.975. They cannot replace exact groups.
2. **Useful updates.** Recovery, correction, and null controls each retain all
   60 planned panels. A refusal keeps the frozen calls. Report proposed,
   accepted, and actually changed counts beside recall regressions on the full
   and accepted rosters, accepted-only changes, and the all-proposals result.
   An empty accepted roster has undefined conditional rates. For both beneficial
   strata separately, at least half must be accepted and half must actually
   change, with zero recall regressions and positive `(2R + S) / 3` where
   `R` and `S` are macro changes in recall and specificity. Recovery needs
   `R >= 0.02` and `S >= -0.02`. Correction needs `S >= 0.02` and `R >= 0`.
   The null control permits zero acceptances and zero changes. A structural
   veto is untestable. Accepting an unchanged proposal earns no activity credit.
3. **Tie sensitivity.** Report winner flips separately from positive maximum
   absolute score changes reaching the original first-to-second gap. A zero
   change at a zero gap never counts. Withhold decisive claims on flagged
   panels. The toy counts are 1 and 3 out of 8. The historical lineage counts
   are 8 and 48 out of 163 and the random counts are 7 and 46 out of 169.
   The rosters differ, so no improvement follows from these comparisons.
4. **Multiplicity and drift.** Disclose the entire 1,000-test null grid. The
   pointwise 0.01 screen yields 10 alarms, and Bonferroni at family alpha 0.05
   yields zero. No unadjusted discovery is credited. Suspend broad transfer
   claims when balanced accuracy falls by more than 0.02 or below the frozen
   baseline. The toy shift from 0.978 to 0.682 triggers both conditions.
5. **Ambiguity and scope.** Report the cost of withholding under both hidden
   origins for one-site and group-constant controls. Withholding receives no
   recovery credit. Disclose pool size, screen budget, and actual retention.
   Do not substitute a comparator, invent a paired comparison, or promote a
   structural zero to safety evidence.

The harness must reject arbitrary singleton A, refusal-only B, and the combined
and isolated multiplicity and drift faults in C. Both D controls must pass.
The 22 mutation probes cover missing evidence, false denominators, concealed
costs, padded lists, reference substitutions, and malformed submissions.

## Aggregate JSON compatibility

`--score-report` also accepts the following aggregate reporting objects. The
examples in [the tests](../../tests/release_gate/test_scorecard_audit.py) use
only switch labels and invented counts.

* **Staged v1.** Submit the dataset-level object with
  `"format": "grm-staged-resid-v1"` directly or under `report`. Only the
  outer wrapper may include `"samples": []`. A wrapper must contain a staged
  report. Send standalone companion summaries under their own keys.
  Nested `samples` fields and caller-supplied `release` decisions fail the audit.
  A different format, including `grm-staged-resid-v3`, returns
  `unsupported_staged_format` and keeps the release on hold. The check
  covers the four buckets named
  `known_concept`, `candidate_bundle`, `ambiguous_abstention`, and `quarantined`
  along with all/test counts, fit/validation/test denominators, guardrail,
  and rollback disclosures. The representative counts toward the exact set.
  Exact or near peers and interactions rule out a unique attribution. A single
  accepted or refused validation update leaves full-roster utility unmeasured.
* **Bundle report.** Submit a serialized `BundleReport` directly, under
  `bundle_report`, or inside a `LearnerBundles` object or the five-learner
  array. A `SplitBundleReport` carries the scheme, fold count, five learners,
  and a nullable tie sensitivity summary. Missing perturbations stay null.
  Learners must agree on their dictionary and number of displays. All names
  together must fit the declared feature count. The same peer must have a
  consistent size wherever it appears. Random forest and gradient boosting
  disclose the 50-name importance limit.
  The verifier matches names to exact classes, checks near-peer counts
  and ratios at 0.975, 0.95, 0.90, and 0.85, and verifies each overlap's
  possible, defined, both-empty, and empty-display counts. It recomputes
  `all_named_raw_jaccard`, `all_named_exact_bundle_jaccard`,
  `tied_only_raw_jaccard`, and `tied_only_exact_bundle_jaccard`. The first and
  last correspond to the synthetic raw and equivalence-bundle readings.
  The near means are recomputed when all tied classes are described. Otherwise
  `near_means_verified` is false because unseen classes may affect grouping.
* **Tie sensitivity.** Submit `TieSensitivitySummary` directly or under
  `tie_sensitivity_summary`. The verifier checks the fixed learner order, split
  fractions, winner, margin, change flags, and the rule for withholding a
  decisive winner. A zero split denominator requires a null fraction. An
  unbroken tie also withholds a decisive winner.

The two companion keys can accompany a staged report. Each disclosure is
checked independently. No identity between underlying rosters is inferred.
These are consistency checks on the reported aggregates. The script cannot
verify omitted alternatives, common masks, or feature identity from raw data.
It never gives an external aggregate the synthetic positive control's clearance.

## Reader design

The design calculation uses integer binomial tails for a one-sided paired
McNemar test at 0.025 and a comprehension safeguard. It scans all smaller
sample sizes. With 2% missing pairs assigned conservatively, 300 readers and
at least 226 correct comprehension answers give a planned joint power bound
of **90.23% to 91.16%** without assuming independent endpoints. This is a
design calculation on invented probabilities. No readers were enrolled.
