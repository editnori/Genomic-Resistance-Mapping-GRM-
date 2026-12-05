# Streaming set operations, matrix export capped at 4,096 tables, and core-panel dosage (`grm kcount`)

This page documents streaming k-mer set algebra (`grm kcount op`), matrix export capped at 4,096 tables (`grm kcount matrix-export`), training-fold core-panel construction (`grm kcount build-core-panel`), and modality-verified core-panel dosage extraction (`grm kcount dosage`), implemented in `src/kcount/ops.rs` and `src/kcount/dosage.rs`. Existing `grm count`, `grm matrix`, `.kset` v1 (`GRMKSET1`), and Revision 14 learners are unchanged by these commands.

## 1. Streaming set operations (`grm kcount op`)

`grm kcount op` runs bucket-by-bucket k-way merge joins across 2 to `4,096` (`REVIEWED_COLUMNS`) input tables in any mix of `.kset` v1 (`GRMKSET1`), `.grk` (`GRMKGR1\0`), and `.ktab` (`GRMKTB1\0`) formats for `k = 5..=64`:

- **`union`:** Keys present in at least one input. Counts are accumulated with checked `u64` arithmetic. Any summed count exceeding `4,294,967,295` (`2^32 - 1`) fails with an error by default; passing `--allow-saturation` clamps overflowing counts to `2^32 - 1` and records both the exact `saturated_counts` count and the saturation flag in the written `.ktab` header and JSON summary. `saturated_counts` records keys whose summed count exceeded `2^32 - 1` during that operation; an input `.ktab` that already carried a saturated `u32::MAX` entry passed through unchanged does not carry `saturated_counts` forward because `.ktab` stores no per-key saturation bit.
- **`intersect`:** Keys present in every input, keeping the minimum count across inputs.
- **`diff`:** Keys present in the first input and absent from all subsequent inputs, keeping the first input's count.
- **`symdiff`:** Keys present in an odd number of inputs (exact symmetric difference for 2 inputs), summing counts across carrying inputs with the same checked `u64` / `--allow-saturation` ceiling capped at `2^32 - 1` and per-operation `saturated_counts` semantics.

### Guardrails and metadata contracts

- **Column cap (`REVIEWED_COLUMNS = 4,096`):** Enforced before opening any input file so passing more than 4,096 paths fails immediately without touching the filesystem.
- **Input integrity and equal `k`:** Stored SHA-256 header digests on `.grk` and `.ktab` inputs are verified on open (`AnyTableReader::open`), decoded `.ktab` counts are checked against header `min_count`, `max_count_observed`, and `saturated_counts <= counts_at_cap`, on-disk digest slots and file lengths are re-verified after decoding before finalizing output, and inputs with unequal `k` are rejected. Because legacy `.kset` v1 (`GRMKSET1`) carries no header checksum, `grm kcount op` refuses any `.kset` v1 input unless `--allow-unchecked-kset` is passed explicitly; with `--allow-unchecked-kset`, every decoded key in every bucket (`0..1024`) is validated to be strictly ascending, to belong to its bucket, to lie strictly below `4^k`, and to unmix to a canonical k-mer (though because `.kset` v1 carries no checksum, a flipped gap byte that still leaves decoded keys sorted, canonical, and in their bucket passes that check).
- **Output extension check and input-overwrite guard:** Output paths must end in `.ktab` by default, or `.grk` when `--presence-only` is set; mismatched extensions, symlink targets, and outputs resolving to any input file are refused.
- **Streaming one-bucket-at-a-time per-run staging writer:** `grm kcount op` streams each finished bucket directly into a unique per-run sibling staging file (`<out>.part.<pid>.<seq>.<nanos>`) created with `create_new` (`O_CREAT | O_EXCL | O_NOFOLLOW`, mode `0o600`, retrying on `AlreadyExists` and never deleting another run's staging file) using single-bucket reusable buffers rather than buffering all 1,024 output buckets in RAM. Each run renames its own unique staging file alone over `<out>` only after all 1,024 buckets decode and input `.ktab` totals and digest slots re-verify; the finished table keeps file mode `0600` (where `main` gave `0644`), and an output name over `220` bytes can be refused, since the staging name adds up to `35` bytes. Three operational properties apply:
  - **Sudden stops:** Normal error exits remove only that run's own staging file and any newly created empty parent directories automatically without modifying an existing file at `<out>`. By contrast, `KILL`, `TERM`, `Ctrl-C`, or power loss can leave the run's staging file (`<out>.part.<...>`) inside any directories the run made, and no rerun removes it; a rerun neither blocks on it nor copies it to `<out>`, and keeps each such file, which can be as large as the output. Any leftover staging file can be removed by hand once no run writes that output.
  - **Counted `.ktab` disk headroom:** For counted `.ktab` outputs, encoded bucket counts spill lazily to an anonymous unlinked temporary file in the output directory only after a non-1 count appears, and are appended before rewinding to write header offsets and the streaming 32-byte SHA-256 digest; a counted `.ktab` output therefore needs temporary disk space in the output directory for its spilled count bytes in addition to the staging table file.
  - **Working memory scaling:** Working memory grows with the number of input tables (one streaming reader per input, up to `4,096`) and the size of the largest single output bucket rather than the whole output table. The benchmark memory figure below holds for keys spread over every bucket; memory follows the largest bucket when keys crowd into one.
- **Reproducible streaming benchmark (`origin/main` `4842fc80` vs streaming writer):** Measured side by side with `/usr/bin/time -v` on one exact synthetic pair of `32,000,000`-base FASTA files generated with seeds `11` and `12` using the script below and counted with `grm kcount count --k 31 --min-count 1` (`seed11.ktab`: `154,528,602` bytes / `147.37 MiB`, `31,999,970` k-mers; `seed12.ktab`: `154,528,816` bytes / `147.37 MiB`, `31,999,970` k-mers):

```python
"""One seeded made-up random sequence as FASTA. usage: fasta.py <seed> <bases> <out>"""
import random, sys
seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rng = random.Random(seed)
with open(out, "w") as f:
    f.write(">r1\n")
    left = n
    while left > 0:
        m = min(left, 1 << 20)
        s = "".join(rng.choices("ACGT", k=m))
        for i in range(0, m, 80):
            f.write(s[i:i + 80] + "\n")
        left -= m
```

| Command (`seed11.ktab` + `seed12.ktab`, `k = 31`) | Output size (`n_kmers_out`) | `main` (`4842fc80`) peak RSS / wall | Streaming (`HEAD`) peak RSS / wall | `cmp` vs `main` |
|---|---:|---:|---:|---|
| `op union` (`.ktab`) | `301,036,668` B (`287.09 MiB`, `63,999,940`) | `304,896 KiB` (`297.75 MiB`) / `8.51 s` | `9,088 KiB` (`8.88 MiB`) / `7.96 s` | byte-identical |
| `op union` (`.ktab`, `ulimit -v 32768`) | `301,036,668` B (`287.09 MiB`, `63,999,940`) | n/a (exceeds `32 MiB` cap) | `9,216 KiB` (`9.00 MiB`) / `8.10 s` | byte-identical |
| `op intersect` (`.ktab`) | `20,582` B (`20.10 KiB`, `0`) | `7,808 KiB` (`7.63 MiB`) / `3.97 s` | `7,808 KiB` (`7.63 MiB`) / `4.05 s` | byte-identical |
| `op union --presence-only` (`.grk`) | `301,028,460` B (`287.08 MiB`, `63,999,940`) | `304,896 KiB` (`297.75 MiB`) / `8.74 s` | `9,216 KiB` (`9.00 MiB`) / `7.69 s` | byte-identical |
- **Presence-only `.ktab` outputs:** When writing `.ktab` (without `--presence-only`), `op` writes the `.ktab` as presence-only whenever every emitted count is `1` or the output is empty (`n_kmers_out == 0`). Because reads dosage requires a non-presence-only `.ktab`, `grm kcount dosage` and `grm kcount matrix-export --mode dosage` refuse such an output under a `reads` core panel.
- **Modality propagation:** Output headers record `reads` if every input records `reads`, `assembly` if every input records `assembly`, and `unknown` otherwise (including any `.kset` v1 input or mixed modalities).
- **Default sample naming:** When `--name` is omitted, output headers and JSON summaries record `"sample"`. Input file stems and paths are never copied into outputs. Explicit `--name` values containing control characters (ASCII `0x00..=0x1f`, `0x7f`, or Unicode C1 controls) are refused.

## 2. Matrix export capped at 4,096 tables (`grm kcount matrix-export`)

`grm kcount matrix-export` checks `REVIEWED_COLUMNS` (`4,096`) before opening any core panel or input table, then streams 1 to `4,096` input tables (`.grk` and `.ktab` inputs are verified by header SHA-256; legacy `.kset` v1 inputs are refused unless `--allow-unchecked-kset` is passed explicitly, in which case every decoded v1 key in every bucket is validated to be strictly ascending, in its bucket, strictly below `4^k`, and canonical, with the same no-checksum caveat as `grm kcount archive` and `grm kcount op`; `--mode dosage` always refuses `.kset` v1 even when `--allow-unchecked-kset` is set) bucket by bucket into four deterministic files under `--out-dir` (`missing_mask.tsv`, `features.tsv`, and `matrix.tsv` are staged as `.part` files and finalized only after all buckets decode and `.ktab` header totals validate, leaving no partial output files behind on mid-stream errors):

- `features.tsv`: `feature_idx`, `mixed_key_hex`, `kmer_seq`, `support`. `support` counts raw table presence across all input tables, including samples flagged `missing_core_coverage = 1` in `--mode dosage`.
- `matrix.tsv`:
  - `--layout sparse` (default): `feature_idx`, `sample_idx`, `value` for valid present non-zero entries (`1` for `--mode pa`, exact `u32` count for `--mode counts`, `count / d_core` to 6 decimal places for `--mode dosage`). In `--mode dosage --layout sparse`, samples with `insufficient_core_coverage` are recorded only in `missing_mask.tsv` (`missing_core_coverage = 1`) and `manifest.json`; no per-feature `NA` rows are emitted into `matrix.tsv`. A k-mer present only in missing-coverage samples appears in `features.tsv` with its raw-table `support` and emits zero rows in sparse `matrix.tsv`.
  - `--layout dense`: `feature_idx` followed by one column per sample (`0`/`1` for `--mode pa`, exact `u32` count for `--mode counts`, `count / d_core` to 6 decimal places for passing samples in `--mode dosage`, and explicit `NA` in every row of a column whose sample has `insufficient_core_coverage`).
- `missing_mask.tsv`: `sample_idx`, `sample`, `missing_core_coverage`, `dosage_status`, `d_core`, `core_breadth`.
- `manifest.json`: schema version, `k`, `mode`, `layout`, sample count, feature count, missing-sample count, per-sample mask entries, and SHA-256 digests of `features.tsv`, `matrix.tsv`, and `missing_mask.tsv`.

### Filtering and anonymized naming

- **Support and prevalence bounds:** `--min-support`, `--max-support`, `--min-prevalence` (`[0.0, 1.0]`), and `--max-prevalence` (`[0.0, 1.0]`) filter emitted rows by raw-table `support` and `support / n_samples` across all inputs (including `missing_core_coverage` samples in `--mode dosage`).
- **Default column labels:** Unless `--sample-names` is explicitly provided (with one unique non-empty name per input; values containing control characters are refused), columns are labeled `"s000001"`, `"s000002"`, ..., never copying input filenames, stems, or embedded table header names into `matrix.tsv`, `missing_mask.tsv`, or `manifest.json`.
- **Control-character validation across modes:** When `--expected-fold-id` or `--core-panel` is supplied to `grm kcount matrix-export`, control characters in `--expected-fold-id` or in the panel's `fold_id` are refused before opening inputs in every mode (`--mode pa`, `--mode counts`, and `--mode dosage`). In particular, `--mode pa --expected-fold-id`, `--mode counts --expected-fold-id`, `--mode pa --core-panel`, and `--mode counts --core-panel` refuse control characters where `main` previously ignored them.

## 3. Core-panel construction and modality-verified dosage (`src/kcount/dosage.rs`)

### What the code verifies vs what the caller must supply

`grm kcount dosage` and `grm kcount matrix-export --mode dosage` verify:

1. **Core-panel schema and canonical digest:** `CorePanel` (`schema_version = 1`, `k` in `5..=64`, non-empty unique canonical sorted k-mers) requires a non-empty `panel_sha256` matching `SHA-256("GRM-CORE-PANEL-V1\n" || "schema_version=...\n" || "k=...\n" || "input_type=...\n" || fold_id_tag || sorted_canonical_kmers)`, where `fold_id_tag` is `"fold_id=none\n"` when `fold_id` is absent or `"fold_id=some:<byte_len>:<utf8>\n"` when present. Missing, empty, or mismatched digests (including unauthenticated `fold_id` edits) and unsorted or non-canonical `kmers` are refused unconditionally.
2. **Stored table modality and integrity:** `.ktab` SHA-256 integrity is verified on open, decoded counts are checked unconditionally against header `min_count`, `max_count_observed`, and `saturated_counts <= counts_at_cap` along with post-decode digest-slot and file-length re-checks, and the table header's stored `InputModality` (`reads` or `assembly`) must match `panel.input_type` (reads dosage also requires a counted, non-presence-only `.ktab`). Tables with `InputModality::Unknown` or cross-modality headers are refused even if `--input-type` on the CLI agrees with the panel. When `--input-type` is supplied, both the CLI flag and the stored `.ktab` header modality must match `panel.input_type`.
3. **Optional fold identifier:** When `--expected-fold-id <ID>` is passed, `panel.fold_id` must equal `<ID>`. Because `fold_id` is covered by `panel_sha256`, editing `fold_id` without recomputing `panel_sha256` fails before fold matching. Control characters (ASCII `0x00..=0x1f`, `0x7f`, or Unicode C1 controls) are refused in `panel.fold_id`, `--fold-id`, and `--expected-fold-id` (including when `--expected-fold-id` or `--core-panel` is passed to `grm kcount matrix-export` under `--mode pa` or `--mode counts`).
4. **Exact `k` matching and target panel validation:** Sample table `k`, core panel `k`, and optional target panel `k` must all agree. Each target in `--targets` must have a name containing no control characters and list at least one valid DNA k-mer of length `k`, and duplicate canonical k-mers within a single target (including reverse-complement duplicates) are refused with an error naming the offending target.
5. **Core-coverage thresholds and explicit missingness:** `d_core` is the exact median count across core k-mers with count `>= min_count` (average of the two middle values for even length), and `core_breadth` is `core_detected / core_panel_size`. When `d_core < min_core_depth` (default `10.0`) or `core_breadth < min_core_breadth` (default `0.80`), `dosage_status` is `"insufficient_core_coverage"` and every normalized dosage field (`normalized_dosage`, `detected_normalized_dosage`, and per-k-mer `dosage`) serializes as JSON `null` (`None`).
6. **Optional QC file (`--qc-json`):** The file is one JSON object, either a bare object of QC fields or a wrapper `{"qc": {...}}`. The accepted QC keys are `total_reads`, `total_bases`, `valid_bases`, `masked_bases`, `gc_fraction`, `usable_read_len_median`, `usable_read_len_mean`, `usable_read_len_p10`, `usable_read_len_p90`, `n50`, and `singleton_fraction`, plus the metadata keys `is_fastq` and `min_qual_applied`, which are read and dropped. A wrapper may also carry the top-level keys `sample`, `k`, `key_width_bits`, `modality`, `min_count`, `max_count`, `distinct_retained`, `max_count_retained`, `saturated_counts`, `presence_only`, `spilled_to_disk`, `partitions`, `minimizer_len`, `fnv64`, `keys_sha256`, `counts_sha256`, `sketch_hex`, and `histogram`, which are ignored. The JSON file written by `grm kcount count --meta-out <FILE>` carries those exact 19 top-level keys (`sample` through `qc`) and 13 `qc` keys (`is_fastq`, `min_qual_applied`, and the 11 QC metrics), so `--meta-out` output is accepted directly by `grm kcount dosage --qc-json <FILE>` (verified end-to-end by `cli_dosage_accepts_kcount_count_meta_out_as_qc_json`). Any other key, at the top level or inside `qc`, is refused, so a full count-summary file with extra keys is refused and a misspelled key such as `total_base` is refused. A QC field that is missing is allowed and is written to the report as `null`; a QC field set to `null` is refused and the error names the field. An object that writes the same key twice, at any depth, is refused and the error names the key (the JSON reader would otherwise keep the last value silently); the same holds for `--targets`. Fractions (`gc_fraction`, `singleton_fraction`) outside `[0.0, 1.0]`, negative read lengths, and non-finite or non-numeric values are refused. When `--qc-json` is omitted, every QC field serializes as JSON `null` (not `0` or `0.0`).
7. **Default naming:** `grm kcount dosage` defaults `--name` to `"sample"` and never copies input filenames, paths, or embedded table names into `dosage.json`. Explicit `--name` values containing control characters are refused.

**Caller responsibility:** When constructing a core panel for cross-validation with `grm kcount build-core-panel` (`build_training_fold_core_panel(tables: &[PathBuf], cfg: &CorePanelBuildConfig)`), the caller must pass only training-fold tables and exclude held-out test genomes; the binary cannot determine split membership from table files alone.

### Building a training-fold core panel (`grm kcount build-core-panel`)

`build_training_fold_core_panel(tables: &[PathBuf], cfg: &CorePanelBuildConfig)` enforces `REVIEWED_COLUMNS` (`4,096`) before opening files, verifies table SHA-256 digests on open (plus `.ktab` decoded `min_count`, `max_count_observed`, and `saturated_counts <= counts_at_cap` and post-decode digest-slot and file-length checks), requires every table to match `cfg.k` and `cfg.input_type`, computes each training table's baseline single-copy median k-mer count from a sorted count histogram, and retains up to `cfg.max_kmers` k-mers:

- **Modality-specific depth and count floor:**
  - For `--input-type reads`, every training table must be a counted (non-presence-only) `.ktab` table (`.grk`, `.kset` v1, and presence-only `.ktab` are refused so `max_copy_factor` cannot silently degrade into a no-op). Baseline depth median is computed over solid k-mers (`count >= 2`, returning an error if a table contains no solid k-mers) and candidate prevalence counts only solid occurrences (`count >= 2`), preventing sequencing-error singletons (`count == 1`) from collapsing the median to `1.0` or entering the panel.
  - For `--input-type assembly`, all k-mers (`count >= 1`) enter both the baseline depth median and candidate support, accepting counted `.ktab`, presence-only `.ktab`, and `.grk` inputs tagged `assembly`.
- **Selection thresholds:**
  - prevalence across training tables `>= cfg.min_prevalence` (`(0.0, 1.0]`, default `0.95`), and
  - count `<= sample_median * cfg.max_copy_factor` (`>= 1.0`, default `1.5`) in every training table carrying that k-mer (excluding high-copy plasmid or mobile-element k-mers).

The resulting `CorePanel` JSON records its canonical `panel_sha256` (covering `fold_id`) and contains no input file paths or stems.

## 4. CLI usage

```text
grm kcount op union     --input <T1> --input <T2> [...] --out <OUT.ktab|OUT.grk> [--name <NAME>] [--presence-only] [--allow-saturation] [--allow-unchecked-kset]
grm kcount op intersect --input <T1> --input <T2> [...] --out <OUT.ktab|OUT.grk> [--name <NAME>] [--presence-only] [--allow-unchecked-kset]
grm kcount op diff      --input <T1> --input <T2> [...] --out <OUT.ktab|OUT.grk> [--name <NAME>] [--presence-only] [--allow-unchecked-kset]
grm kcount op symdiff   --input <T1> --input <T2> [...] --out <OUT.ktab|OUT.grk> [--name <NAME>] [--presence-only] [--allow-saturation] [--allow-unchecked-kset]

grm kcount matrix-export --input <T1> [--input <T2> ...] --out-dir <DIR> \
  [--mode pa|counts|dosage] [--layout sparse|dense] \
  [--min-support <N>] [--max-support <N>] \
  [--min-prevalence <F>] [--max-prevalence <F>] \
  [--sample-names <S1,S2,...>] \
  [--core-panel <PANEL.json>] [--input-type reads|assembly] [--expected-fold-id <ID>] \
  [--min-count <N>] [--min-core-depth <F>] [--min-core-breadth <F>] \
  [--allow-unchecked-kset]

grm kcount build-core-panel --input <T1> [--input <T2> ...] --k <5..=64> \
  --input-type reads|assembly [--min-prevalence <F>] [--max-copy-factor <F>] \
  [--max-kmers <N>] [--fold-id <ID>] [--out <PANEL.json>]

grm kcount dosage --table <SAMPLE.ktab> --core-panel <PANEL.json> \
  [--name <NAME>] [--input-type reads|assembly] [--expected-fold-id <ID>] \
  [--targets <TARGETS.json>] [--qc-json <QC.json>] \
  [--min-count <N>] [--min-core-depth <F>] [--min-core-breadth <F>] \
  [--out <DOSAGE.json>]
```
