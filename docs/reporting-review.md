# Reporting review

Run the review from the repository root. All three report formats use UTF-8, including when redirected. The first command writes plain text to standard output. The next two write the same report as JSON or HTML. The shell saves the HTML in `reporting-review.html`.

```sh
python3 -I scripts/reporting-review/report.py
python3 -I scripts/reporting-review/report.py --format json
python3 -I scripts/reporting-review/report.py --format html > reporting-review.html
python3 -I scripts/reporting-review/report.py --help
```

The JSON object has `schema_version` set to `1` and two dictionaries, `release` for the published results and `repeats` for the repeat counts.

Text and HTML show percentages to two decimal places. Rates strictly between 0% and 100% that round to either endpoint appear as `<0.01%` or `>99.99%`. JSON gives integer counts and rates as fractions of one at Python floating-point precision. Missing measurements appear as `null`.

## Reading the error limits

The [release screen](release-summary.md#the-error-limits) compares the very major error rate with 1.5% and the major error rate with 3%. The point estimates meet both limits when each observed rate is at or below its limit.

The interval check asks how much uncertainty remains. Both upper bounds of the exact 95% intervals must be at or below their limits to show that both rates meet them. If either lower bound exceeds its limit, the result misses at least one limit. All other results are undecided, even when both observed rates meet the limits. This research screen does not establish clinical suitability.

The command reads published classification counts for the best learner on the lineage split. It does not recompute intervals. Of 274 reports, 268 had both rates available. Point estimates met both limits in 6/268 reports. The interval check divides the same 268 reports into three groups. It confirmed both limits in 0/268, showed a miss in 239/268 and left 29/268 undecided. The totals do not identify which reports appear in both the point and interval groups.

The 6 reports without a lineage result (`release.without_lineage`) are outside the 268, separate from the 29 undecided. The 239 misses (`release.failed`) split into three groups. The published counts include 233 very major error (VME) misses and 150 major error (ME) misses. Adding them counts each double miss twice, so 233 + 150 − 239 gives 144 reports missing both limits (`missed_both`). Subtracting those 144 from each count leaves 89 VME only (`missed_vme_only`) and 6 ME only (`missed_me_only`). “Only” leaves the other limit unresolved in the totals. It could be met or undecided.

These four additional integer fields belong to `release`. A zero means no reports in that group. A field absent from an older JSON report means the count is unavailable.

## Checking repeat counts

Use `--histogram <path>` only with an ordinary file containing anonymous ASCII CSV for the same population. A named pipe can block while waiting for input. Omit spaces, quotes and leading zeros. Use the exact header below and whole numbers in all three columns. Each row counts pairs with the same number of records.

- `multiplicity` is the number of records per genome-and-drug pair. Start above zero and list values in strictly increasing order. Skip empty bins.
- `pair_count` must be at least one in each row.
- `conflicting_pair_count` must be between zero and the row's pair count, inclusive. A pair with one record cannot conflict.

The [Revision 14 counts](../reference/release-summary/rev14-274-20261112/path.json) give 1,063,628 eligible pairs, including 3,823 conflicting pairs. Both column totals must match. Multiply each multiplicity by its pair count and add the products. The result must be at most 1,232,660 records.

The [curation counts](release-summary.md#curation-path) explain that ceiling. From 1,285,111 records, subtract 9,756 excluded by name and 42,695 with neither a call nor a MIC. The release gives no count for records skipped on genomes that failed checks, so the actual total can be lower.

Across all pairs, 3,823 / 1,063,628 gives 0.36%. The release omits the denominator for the conflict rate among repeated pairs. Assuming every pair needs one record and every conflict needs at least two, at least 3,823 pairs repeat. Each repeat needs an extra record, so at most 1,232,660 − 1,063,628 = 169,032 pairs repeat. The conditional lower bound on the conflict rate among repeated pairs is 3,823 / 169,032 (about 2.26%). The upper bound is 100%.

With a valid CSV the command reports the record total, the number of pairs with two or more records and the conflict count divided by that number. The JSON bounds then coincide with the supplied result. Invalid input stops the command with a generic error and no report.

## Synthetic example

This example uses the published pair and conflict totals. The distribution across one and two records is invented. Save the following as `example.csv`.

```csv
multiplicity,pair_count,conflicting_pair_count
1,1053628,0
2,10000,3823
```

```sh
python3 -I scripts/reporting-review/report.py --histogram example.csv
```

The example has 1,073,628 records and 10,000 repeated pairs. Its conflict rate among repeated pairs is 3,823 / 10,000 = 38.23%. This percentage describes only the synthetic example. Matching the totals cannot prove where a table came from. Two entries for a pair need not represent separate tests. A conflict alone does not establish a measurement error.

## Tests

```sh
python3 -I -B -m unittest discover -s tests/reporting_review
```
