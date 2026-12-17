# Laboratory record counts

The Rust example `lab-distribution` produces both distributions in the raw
measurement chart. It uses the same record reader as GRM. It reads one local
JSON object per line and writes a single JSON report to standard output.

Run from the repository root with a snapshot file, or pass `-` to read a pipe.

```sh
cargo run --locked --example lab-distribution -- genome_amr.jsonl > distribution.json
cargo test --locked --example lab-distribution
```

- `values` lists each positive, finite number reported in mg/L in numeric
  order. Each row contributes to one count. `number` includes a missing
  sign or `=`. A report of `<=1` adds one to `upper_limit` at 1, and
  `>1` adds one to `lower_limit` at 1. The true value behind a limit is
  unknown.
- `records_per_id` counts IDs by their number of qualifying rows. An entry
  of `"3": 10` means ten IDs each have three rows. The report contains
  neither individual IDs nor per-ID values.

Each snapshot defines its own time span. The counter pools all drugs and
organisms, with no normalization, unit conversion or deduplication. It reports
other units, missing or nonnumeric values, and nonpositive values separately.
Malformed records and unknown signs on positive mg/L rows stop the count
before any report is written.

`lab_records_counts.py` reproduces a different, historical report from the
tables documented in [the reference notes](../../reference/lab-records/README.md).
