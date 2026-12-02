# Bounded-memory parallel super-k-mer counter (`grm kcount count`)

This page documents the bounded-memory parallel super-k-mer counting engine (`src/kcount/superkmer.rs`) and the `grm kcount count` CLI command. Existing `grm count`, `grm matrix`, `.kset` v1 (`GRMKSET1`), and Revision 14 learners are unchanged.

## 1. Three-stage bounded-memory pipeline

`grm kcount count` supports `k = 5..=64` (dispatching to the `u64` path for `k <= 32` and the `u128` path for `k = 33..=64`) over plain or `.gz` (including multi-member gzip) FASTA and FASTQ inputs:

1. **Stage 1 (Parallel record-aligned ingest and minimizer partitioning):** Reads FASTA/FASTQ inputs in record-aligned chunks sized to `--max-memory-mb`, streaming FASTA sequence bytes in bounded slices so both wrapped multi-line and unwrapped single-line FASTA contigs exceeding the chunk threshold split with `k - 1` base overlap while tracking full contig lengths. Effective worker concurrency scales with `--max-memory-mb` (1 worker on the calling thread for `<= 96 MiB`, up to 2 workers for `97..=192 MiB`, up to 4 workers for `193..=384 MiB`, and all Rayon threads above `384 MiB`). Worker threads reuse amortized scratch buffers to extract canonical `m`-mer minimizer super-k-mers (packed 2-bit, up to 255 bases per super-k-mer) using the public-domain SplitMix64 finalizer multipliers (Steele, Lea, and Flood, OOPSLA 2014) for strand-invariant minimizer ordering. Read/contig QC metrics (median, p10, p90, mean usable length, GC fraction, and N50) are accumulated in exact length-frequency histograms rather than per-read vectors. Whenever buffered super-k-mer bytes reach the ingest budget, partition chunks spill into a single open-and-immediately-unlinked anonymous file created under `--tmp-dir`.
2. **Stage 2 (Bounded-concurrency partition counting):** When the estimated in-memory footprint exceeds half of `--max-memory-mb` (or Stage 1 spilled), all partitions stream from the packed anonymous Stage 1 spill file (`1` FD total across all partitions) using Rayon's pool capped to the memory-scaled worker count (no separate `std::thread::scope` pools). Skewed partitions that exceed a worker's key cap are sub-chunked, sorted, collapsed to `(key, u64)` runs, packed into a single anonymous sub-run file (`1` FD per spilling partition, bounded per-run read buffers), and k-way merged with checked `u64` addition. Retained `(mixed_key, count)` pairs are routed into a single packed anonymous shard file (`1` FD total) indexed across 256 super-buckets (each covering 4 of the 1,024 output buckets) and flushed whenever shard buffers reach budget. The Stage 1 spill file is closed and reclaimed as soon as Stage 2 finishes.
3. **Stage 3 (Single-super-bucket streaming finalization):** Loads one super-bucket (`1/256` of retained k-mers) at a time from the packed shard file, sorts its 4 output buckets, computes FNV-1a64, `keys_sha256`, `counts_sha256`, and bottom-`s` MinHash sketch, streams Golomb-Rice key and count payloads directly into verified `.ktab` (`GRMKTB1\0`) and/or `.grk` (`GRMKGR1\0`) `.part` files (using an anonymous unlinked temporary file for spilled count payloads), writes the full header SHA-256 digest in a 64 KiB streaming pass, and atomically renames into place.

## 2. Optional indexed parallel `--profile-out`

When `--profile-out` is requested, after Stages 1 to 3 finish and release their working buffers, the counter loads a compact sorted-key lookup index (`keys: Vec<K>`, optional `counts: Vec<u32>` omitted for presence-only tables, and an 18-bit sub-bucket directory for `k >= 9`, or 10-bit for `k < 9`). Inputs are streamed in record-aligned chunks (appending FASTA contigs directly into the chunk buffer without double-buffering; each contig is buffered once to emit its `.prof.bin` record header), positional k-mer counts are looked up and run-length (capped at `MAX_PROFILE_RUN = 256`) + zigzag-delta ULEB128 encoded on the fly without allocating per-read `Vec<u32>` buffers, and encoded records are written in exact input order to a verified `.prof.bin` (`GRMPRF1\0`) file recording `modality` and `saturated_counts` in its 72-byte header. Note that `--profile-out` holds the compact index of retained k-mers in memory (about 12 bytes per retained `u64` k-mer for counted tables, or 8 bytes when presence-only), in addition to the chunk buffer.

## 3. Contracts and guardrails

- **Count ceiling (`u32` capped at `2^32 - 1`):** Exact `u64` occurrence counts are checked against `4,294,967,295` (`u32::MAX`). Exceeding `2^32 - 1` fails with an error by default; passing `--allow-saturation` clamps overflowing counts to `u32::MAX` and records the exact number of clamped retained k-mers in `saturated_counts` (in `.ktab` and `.prof.bin` headers and JSON summaries) and all observed saturated k-mers in `histogram.saturated_total`.
- **Input modality (`--input-type auto|reads|assembly`):** Default `auto` detects FASTQ inputs as `reads`, FASTA inputs as `assembly`, and empty inputs as `unknown`, storing the resulting `InputModality` byte in every written `.ktab`, `.grk`, and `.prof.bin` header. Passing `--input-type reads` on FASTA, `--input-type assembly` on FASTQ, or mixing FASTA and FASTQ records in any order (within one file or across files) fails with an error. Empty inputs keep `qc.is_fastq = false` even when `--input-type reads` is set.
- **No input filename or record-ID leaks by default:** When `--name` is omitted, headers and JSON reports record `"sample"`. In `.prof.bin`, sequence records use anonymized sequential labels (`r000001`, `r000002`, ...) unless `--keep-record-ids` is explicitly passed.
- **CLI validation and output safety:** `--minimizer-len` requires `1 <= m <= min(k, 31)`, `--min-count` requires `>= 1`, `--max-memory-mb` requires `>= 1`, `--min-qual` compares quality bytes in `u16` (`q < 33 + min_qual`, avoiding saturation above `min_qual = 222`), output extensions must match the format written (`.ktab` for counted tables, `.grk` for `--presence-only` and `--gr-kset-out`), and duplicate or `.part`-colliding output paths across `--out`, `--gr-kset-out`, `--profile-out`, `--hist-out`, and `--meta-out` are rejected before Stage 1 begins. `CountSummary.presence_only` is `true` whenever `--presence-only` is passed or all retained counts equal 1. Under `--presence-only`, `CountSummary` (stdout JSON and `--meta-out`) still reflects counted statistics (`max_count_retained`, `counts_sha256`, and `histogram`) computed prior to presence-only `.grk` serialization, while the written `.grk` stores keys only without counts.
- **Abundance peak note:** `histogram.peak_coverage` reports the mode over counts `>= 2` (smallest count breaks ties, or `1` if only singletons, or `0` if empty). On high-error raw read sets without abundance filtering, colliding error 2-mers (`f2`) can outnumber the true genome coverage peak.
- **Anonymous unlinked spills and stale-folder cleanup:** On Unix, every spill file is created inside a temporary `grm-kcount-<pid>-<nonce>` directory under `--tmp-dir` and immediately unlinked along with the empty directory while keeping only the open file descriptor (~2 to 3 FDs total across the run). The OS kernel reclaims all spilled blocks immediately on exit or abrupt signal (`SIGINT`, `SIGTERM`, `SIGKILL`) with native OS signal termination status and zero leftover spill files or directories. At startup, any pre-existing stale `grm-kcount-<old_pid>-<nonce>` directories in `--tmp-dir` whose `<old_pid>` is absent from `/proc` on Linux are removed without touching live processes' directories.
- **Determinism and `.kset` v1 parity:** Output `.ktab`, `.grk`, `.prof.bin`, `.hist.json`, and summary JSON files are byte-for-byte SHA-256 identical across thread counts (1 vs 8 threads) and across spill vs in-memory runs. For `k = 5..=32`, keys, `n_kmers`, `fnv64`, bottom-1000 sketches, and `convert-v1` `.kset` bytes match `grm count` bit for bit.

## 4. CLI usage

```text
grm kcount count --input <FASTA/FASTQ[.gz]> [--input <FILE> ...] \
  --k <5..=64> --out <OUT.ktab|OUT.grk> \
  [--name <SAMPLE>] [--input-type auto|reads|assembly] \
  [--gr-kset-out <OUT.grk>] [--hist-out <OUT.hist.json>] \
  [--meta-out <OUT.meta.json>] [--profile-out <OUT.prof.bin>] [--keep-record-ids] \
  [--min-count <N>] [--max-count <N>] [--allow-saturation] [--min-qual <Q>] \
  [--sketch-size <S>] [--max-memory-mb <MB>] [--partitions <16..=1024>] \
  [--minimizer-len <1..=min(k,31)>] [--presence-only] [--tmp-dir <DIR>]
```

## 5. Comparison with `grm count` and synthetic benchmarks

`grm count` processes multiple small bacterial assemblies concurrently in memory inside a single process and writes presence-only `.kset` v1 files for `k <= 32`; spawning one `grm kcount count` process per small assembly carries higher per-process and partitioning overhead. `grm kcount count` targets large raw read sets, `k = 5..=64`, bounded working memory, exact `u32` counts, abundance histograms, read QC metrics, and verified `.ktab`/`.grk`/`.prof.bin` outputs.

Measured locally by the author (not a committed benchmark fixture) on a synthetic 300 Mbp noisy FASTQ (`2,000,000` reads of 150 bp sampled from a 5 Mbp synthetic genome with `2,999,578` substitutions, `69,974,896` distinct 31-mers at `--min-count 1`, `9,041,976` retained 31-mers at `--min-count 2`, release build with overflow checks on Ubuntu 24.04, 12 vCPUs at default multi-core threads):

| Run | `--min-count` | `--max-memory-mb` | `--profile-out` | Spilled | Wall time | Peak RSS | RSS / budget |
| --- | ---: | ---: | --- | --- | ---: | ---: | ---: |
| Table only (`.ktab`) | 1 | 64 | no | yes | 77.92 s | 45,628 KiB (44.56 MiB) | 0.70x |
| Table only (`.ktab`) | 1 | 256 | no | yes | 37.27 s | 162,272 KiB (158.47 MiB) | 0.62x |
| Table only (`.ktab`) | 1 | 1,024 | no | yes | 31.43 s | 371,948 KiB (363.23 MiB) | 0.35x |
| Table only (`.ktab`) | 2 | 512 | no | yes | 11.92 s | 266,740 KiB (260.49 MiB) | 0.51x |
| Table + `--profile-out` | 2 | 512 | yes | yes | 76.94 s | 273,444 KiB (267.04 MiB) | 0.52x |

All three `--min-count 1` `.ktab` outputs (`64`, `256`, and `1,024` MiB; `397,667,069` bytes, `5.683` bytes/k-mer) matched byte for byte by SHA-256 (`b1abb068ad4d67b792c133deb7514c9d67675b98da92013d34a563f7ed445abf`), both `--min-count 2` `.ktab` outputs (`54,727,004` bytes) matched byte for byte (`eeb99fa7d71d04348a0d84d72cff354143eddb512c42ca8198b5f2a6f11d749f`), all runs left zero temporary spill files in `--tmp-dir`, and `grm kcount inspect --verify` validated both `.ktab` and the `289,539,002`-byte `.prof.bin` (`2,000,000` sequences, `300,000,000` bases, `modality = "reads"`, `saturated_counts = 0`).
