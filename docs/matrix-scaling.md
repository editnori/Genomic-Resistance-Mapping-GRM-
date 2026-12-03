# Matrix merge beyond the packed-key ceiling and the disk budget

`grm matrix` (`src/matrix.rs`) merges one kset per genome into the species
pattern matrix. This note covers two limits on large MTB cohorts and the
software built for them:

1. The packed merge key, which capped cohorts at 4,096 genomes (k = 31) or
   1,024 (k = 32). A wide-key fallback lifts it.
2. Disk and open files: the stock merge needs every genome's kset on disk
   and open at once. A prototype out-of-core merge over column-block
   partials needs only one block of ksets at a time.

Status: the wide key, the column-block switch and the disk-sparse path below
are all on `main`, and every default command keeps the stock `build`.
Independent review closed the re-save space check (M1), expected-k binding
(L1), orphan-partial cleanup (L2), and durable matrix save; the wiring
below includes the review's durable-block-directory precondition (R2). The
M. tuberculosis 4,000-genome run of 6 Nov 2026 (release
`data-mtb4k-r12-20261106`, evaluation revision 12) built its matrices on the
disk-sparse path, with `--block-width 128` (`ops/boat-kit/kit/mtb-box.sh`
and `scripts/mtb-4k/README.md`, last present in commit `039f071`, before
those retired run kits were removed). This page holds none of its figures.

Two opt-in commands call the out-of-core path. `grm matrix --column-blocks N`
(since 15 Nov 2026; below, "The column-block switch") keeps every kset, so it
is not the disk-sparse sequence. `grm matrix --disk-sparse` and
`grm pipeline --disk-sparse` (below, "Pipeline wiring") delete each block's
ksets once its partial verifies. Without either flag, `grm matrix` and
`grm pipeline` call `build`.

The wide key removes the packed **algorithmic** ceiling, not the downstream
safety gate. Every public build/merge entry point, and `FeatureMatrix::load`,
refuses more than `REVIEWED_COLUMNS` (4,096) columns. `Dataset::project`, the
learners, annotation, and reports have not been reviewed past that size.
Only private functions in this module's tests can merge larger synthetic
cohorts; there is no environment variable or production configuration that
lifts the cap.

## 1. The packed key and its ceiling

A kset splits the 2k-bit value range into 2^10 buckets (`BUCKET_BITS`). The
merge reads the same bucket from every genome and sorts it by k-mer, which
groups each k-mer's genomes together. The original merge packs each entry
into one u64,

    (k-mer bits below the bucket prefix) << ceil(log2 n) | genome index

and radix sorts it. That needs `2k - 10 + ceil(log2 n) <= 64`, so at most
2^(74 - 2k) genomes:

| k | genomes the packed key holds |
|---|---|
| 32 | 1,024 |
| 31 | 4,096 |
| 30 | 16,384 |
| 27 | 1,048,576 |

Past that, the old code refused to merge (the guard) rather than truncate.
The wide key lifts only this key-size ceiling. The separate 4,096-column
review gate still applies to every public construction path and to loading
a saved matrix.

### Wide-key fallback

`merge_key(k, n)` picks the key for each merge:

- **Packed**, the unchanged fast path, whenever the inequality holds.
- **Wide** otherwise. Each entry is a `(u64 k-mer bits, u32 genome index)`
  tuple, sorted with `sort_unstable`. A bucket's k-mers are visited in the
  same ascending order and grouped by the same code, so patterns, their
  numbering, support, k-mer lists, and summary counts are what the packed
  key would give if it had the bits.

What did not change: k, genome (column) order, the presence and support
rules (`min_support <= support <= n - min_support`), pattern deduplication
and numbering, the file format, and `Dataset::project`.

Guards, all hard errors and never truncation:

- `build`, `write_partial`, and `build_from_partials` refuse any block or
  cohort ending past 4,096 columns before opening their inputs.
  `FeatureMatrix::load` applies the same gate before a saved matrix can reach
  downstream stages. Tests use the private `build_with`,
  `write_partial_with` (with a test `Limits`), and
  `build_from_partials_with`; production code has no uncapped public option.
- Mixed k and duplicate genome names are rejected before the merge. Partial
  columns carry names and per-kset FNV digests, and may not duplicate a name.
  `build_from_partials` also takes the k the matrix is built at, and names
  any block written at another k.
- A zero gap after a kset's first value in a bucket is a repeated k-mer and
  is rejected. The shared grouping code also rejects a repeated
  (k-mer, genome) entry. Full partial rows are derived from their actual
  presence bits, never from an entry count alone.
- The packed key is never used past its ceiling. Forcing it there (only
  possible from tests) is an error, and the packed bucket merge rechecks
  its bit budget.
- n must fit the u32 genome index and support counters (n <= 2^32 - 1).
- Pattern ids stay below 2^32 - 1, globally and per bucket.
- When opening inputs runs out of file descriptors (EMFILE/ENFILE), the
  error names the `ulimit -n` needed and what to do instead. `build` points
  to the column-block merge, `write_partial` to narrower blocks, and
  `build_from_partials` to wider blocks. The merge hint counts open blocks,
  not the original number of genomes.

When the wide key is used, `build` prints one stderr line saying so;
supported cohorts print nothing new.

### Cost of the in-memory merge (`build`)

Per bucket b, let T_b be the number of (k-mer, genome) entries. Mixed values
are spread evenly, so T_b is about T / 1024.

| | packed | wide |
|---|---|---|
| sort | LSD radix, at most 8 byte passes, O(T_b) | pdqsort, O(T_b log T_b) |
| bucket working memory | 8 B key + 8 B radix scratch = 16 B/entry | 16 B/entry tuple, in place |

Unchanged around that: up to `threads` buckets sort at once (`species.rs`
passes `threads_chunk` = 2x the rayon threads). Every kset stays open for
the whole merge, which costs one fd and about 12.3 KB of bucket tables per
genome. The process also needs descriptors for its executable, standard
streams, and other files, so the soft limit must exceed the genome count by
sufficient headroom; exactly `n` is not enough. In particular, the
pipeline's `ulimit -n 8192` does **not** make an 8,193-kset stock build work
by default (and the public 4,096-column gate refuses it first). A private
benchmark past that fd limit must deliberately raise the limit; a future
production path would need the same explicit resource change or column
blocks. A pattern row is `ceil(n / 64)` words (1,032 B at 8,193 genomes),
held twice during the merge. Each kept k-mer costs 16 B in the pair list
plus 8 B in `kmers`.

## 2. Disk: the column-block (out-of-core) merge

### The constraint

The MTB scale-up estimates about 96 GB of temporary ksets for a stock
4,000-genome merge, i.e. about 24 MB per genome. About 47 GB is free and a
30 GiB (32.2 GB) reserve must remain, so about 14.8 GB is usable. The stock
merge needs every kset to exist when the merge starts, so it cannot fit.
It also needs about 4,000 open files at once.

### Assessment

A kset spends about 6 bytes (one LEB128 gap) per (genome, k-mer). An MTB
cohort is clonal: most k-mers occur in nearly every genome, so the same
information as a presence bitset costs 1 bit per (genome, k-mer) plus one
k-mer value per block. Storing blocks of genomes that way, then deleting
their ksets, bounds temporary disk to one block of ksets plus the much
smaller blocks already folded. Merging the blocks k-mer by k-mer needs one
open file per block, and no genome-index key at all, so the packed ceiling
does not apply either.

### Prototype (in `src/matrix.rs`)

- `write_partial(ksets, columns, first_col, out, threads_chunk, reserve_bytes)`
  reads one block of genome ksets (columns
  `first_col..first_col + len`, where `first_col` is a multiple of 64).
  `columns` is the expected genome name and `kset::digest` for every column,
  as recorded in `counted.json`; every kset is read and checked against both
  before a rewrite begins. The partial holds each distinct k-mer once, in
  ascending order per bucket, as a LEB128 `gap << 1 | full`. Unless `full`
  is set (all of the block's actual presence bits are set), the row's
  `ceil(len / 64)` words follow. Nothing is filtered, because support is only
  known once every block is merged.
- The version-2 partial header stores `n_kmers` and `full_rows`, followed by
  each column's name and kset digest. The adjacent
  `<out>.receipt.json` repeats those fields and records the partial's byte
  length and SHA-256. The partial and receipt are written through temporary
  files, `sync_all`ed, renamed, and followed by a parent-directory sync.
  The caller first makes a new block directory and its ancestors durable with
  `create_partial_dir` (review finding R2). Success therefore means both are
  durable before a caller deletes ksets.
  Temporary suffixes append to the whole file name, so `x.a` and `x.b`
  cannot collide. Only one writer may write a given block at a time: two
  writers to the same `out` share, and truncate, `<out>.part`.
- A rewrite retires the old receipt and partial before writing the new one.
  An error before the partial's rename removes the temporary file; a missing
  receipt, a leftover `.part`, or a partial without its matching receipt is
  not a resumable block. If the directory sync after the rename fails, or
  the receipt's write does, the renamed partial and any receipt are removed
  again and the directory synced, so the failure holds no disk. If that
  cleanup fails too, the error says so and names both files to delete. A
  failed rewrite consequently leaves no stale block that a later merge can
  accept.
- `build_from_partials(partials, columns, k, min_support, threads_chunk)`
  requires the expected genome/kset-digest list and the k the matrix is
  built at (the config's). It opens one fd per block, verifies every
  receipt's SHA and byte count against its file, checks the receipt against
  the header, refuses a block written at another k, and then checks every
  column against the expected name and digest. Thus a catalog change,
  re-assembly/recount, k change, file replacement, edited receipt, or
  interrupted rewrite is refused rather than silently reused, and the error
  names the block to rewrite. The k check is needed on its own: a kset
  digest covers values only, so every empty kset has the same digest at
  every k, and a block whose columns are all empty would otherwise match at
  the wrong k. Blocks must tile columns 0..n in order, without gaps,
  overlaps, or duplicates. For each bucket it k-way merges the blocks by
  k-mer, joins their rows at word offsets, and uses the same pattern
  collector and global assembly as `build`.
- The partial reader validates magic/version, reserved zero bytes, k, bucket
  width, block alignment and cap, bounded name and width allocations,
  per-bucket counts and offsets, strictly ascending in-bucket k-mers, clear
  tail bits, non-full row support, and the header's full-row total during the
  merge. The supported-cohort result is byte-identical to `build`, including
  genome order. As with `build`, the pipeline caller must fill the matrix
  summary's `kset_digests` from its counted manifest.
- The binding protects against accidental change, not deliberate forgery.
  Kset digests are 64-bit FNV, and the receipt is plain JSON that anyone
  who can write the partial can also rewrite. `KsetReader::open` does not
  check a kset's reserved header bytes; this predates the partials and does
  not weaken them, because the digest covers every value read.

### Pipeline wiring (`species.rs`, `main.rs`)

The opt-in commands are `grm matrix --disk-sparse` and
`grm pipeline --disk-sparse`, with `--block-width` defaulting to 256. Width
must be a multiple of 64 and no more than 4,096. A fresh direct sparse matrix
builds `counted.json` incrementally at the pipeline default k = 31; an
existing manifest keeps its k. Sparse pipeline mode cannot be combined with
`--drop-ksets`. Stock commands keep their old behavior.

`grm matrix --disk-sparse` counts, so it passes the same catalog gate as
`grm count` before it counts, writes or deletes anything: a catalog that does
not load stops it unless `--allow-missing-catalog` is given, and the catalog
it then counts with is the one that loaded (never a silent fallback to no gene
calls). Ksets counted with a catalog are never replaced by a count without
one.

Every sparse write stays inside the data root (`src/confine.rs`). The root may
be a link, resolved once; below it, the species directory, `ksets`, `matrix`,
`matrix-partials` and the run directory must be real directories, checked
component by component and against their canonical path. Temporaries are
created with `O_CREAT | O_EXCL | O_NOFOLLOW` (a stale regular temporary is
removed first) and renamed only over a regular file or nothing; matrix
binaries are unlinked and created anew rather than truncated. A link or other
non-regular entry where a lane file belongs (manifests, sidecars, kset
temporaries, matrix files, run files) is refused before any work. Ksets
themselves may be links into a shared store: they are only read.

The caller now performs this sequence under an exclusive species-directory
lock (the OS releases it on process death):

    derive selection, config k and catalog version
    refuse links where it writes; refuse another run's unfinished partials
    refuse ksets it did not create that do not read at k
    create the hashed run directory and its ancestors durably
    for each block of W genomes, in column order:
        record which kset paths predated the block
        preflight the block's ksets at their upper bound against the reserve
        count only this block; each kset and sidecar claims its exact length
          from one reserve ledger shared by the counting threads
        persist counted names, digests, sketches and any pending selections
        write_partial, then verify its receipt, SHA, k and columns, and read
          it back: each column's k-mers must number counted.json's n_kmers
          and hash to its kset digest
        only then delete this block's ksets that were absent when it started
        durably advance the folded-column position
    build_from_partials(all partials, all expected columns, config k)
    save_with_reserve(matrix dir, 30 GiB)
    hash the saved files and load them back
    record that verified digest, then remove only this run's expected files

A run directory is named by SHA-256 of the exact selection, k, catalog
version and block width. `run.json` holds that config, the active block's
preexisting paths, the folded position and, after saving, the matrix summary
and digest. `counted.json` explicitly lists pending selections, so ordinary
count/structure/matrix/learn cannot mistake a partial count for a complete
one. A current matrix and complete sketches allow an early no-op return.

Resume reconstructs the same expectations from these manifests. A missing,
orphaned or stale active block is rewritten after its temporary files are
removed; its ksets are retained until a replacement verifies. A folded block
is re-verified, content included, on every resume; a stale or edited one is
rejected rather than silently used, even when its receipt was edited to
match. Unknown files, non-regular cleanup targets and files without an owning
manifest are hard errors, never recursive-deletion candidates. Only the
current run is cleaned. A non-empty run of another config (another
selection, k, catalog or block width) is neither adopted nor removed: a new
run is refused while it exists, so its partials are never orphaned, and
restoring its inputs resumes it. An empty run directory, which an
interrupted cleanup can leave, is removed.

A kset that predates a block is an input: it is read, may get a new sidecar,
and is never rewritten or deleted. One at another k, unreadable, or (without
a sidecar) different from a fresh count of its FASTA, is refused. A complete
`counted.json` (a stock `grm count`, or a finished sparse run rebuilt at
another min_support) is adopted block by block; ksets it no longer has are
recounted and must reproduce its digests. A run that already saved its
matrix finishes its cleanup at that matrix's min_support before another is
built. Resuming a saved run syncs the matrix files, `run.json` and their
directories again before any partial is removed.

A disk-sparse count's `Counted` also stores the bottom-sketch of the same
counted values. A stock `grm count` stores none, so its `counted.json` and
sidecars keep the bytes they had before sketches; a sparse run that adopts
a stock count adds the sketches from the kept ksets. Structure uses real
ksets whenever they exist and these k/digest-bound sketches after sparse
deletion. All current MTB probe assays are unsupported before any
kset read. A species with kset-backed assays stops with an explicit error in
sparse mode rather than triggering the stock all-genome recount.

The small matrix-only equivalence test and benchmark simulate the lower-level
sequence; `src/species/sparse_tests.rs` exercises the actual caller, including
stock byte equality, ownership, resume, mixed k, low fds, reserve failures,
save failure and saved-digest verification.

### The column-block switch (`grm matrix --column-blocks N`)

`species::build_matrix` with `Some(N)` takes the expected names and kset
digests from `counted.json` and the k from its `k`, writes one partial per
N genomes in counted order to `species/<slug>/matrix-partials/` (block
`b` holds columns `b * N` onward), merges them with
`build_from_partials`, saves the matrix as the default path does, and
then removes the folder. Each block prints one line, and the run prints
the partial bytes in total. Without the switch, `build_matrix` calls
`build` exactly as before and leaves `matrix-partials/` alone.

The switch refuses, before anything is read or written:

- a width N that is not a positive multiple of 64;
- a `matrix-partials` that is a symbolic link. The blocks would be
  written at its target, and the removal would remove only the link. The
  message says it is a link, and the link and its target are left as
  they are.
- a `matrix-partials` that holds a `--disk-sparse` run, a folder named by
  that run's 64-digit config digest. Its blocks can be the only copy of
  genomes whose ksets that run deleted, and the switch's removal at its
  end, failed or not, would delete them. The message names the folder and
  says to finish that run first. Other leftovers there are a stopped
  column-block run's and are removed as before.

Once `counted.json` is read, and before any block is written, it refuses
more than `REVIEWED_COLUMNS` (4,096) genomes with the default path's
message.

It is the smallest wiring that lets one species' matrix be built both
ways with the repository's own command and the five files compared. It is
not the disk-sparse sequence:

- Every kset stays on disk, so it saves no disk; it adds the partials
  until they are removed.
- It passes a reserve of 0 to `write_partial`, so only the plain
  free-space check applies. A full disk stops the run at the block being
  written, and the error names that block and its file. On a small
  tmpfs that held block 0 (synthetic cohort):

      Error: write column block 1 (columns 64..128) to .../matrix-partials/block-0001.kpart

      Caused by:
          No space left on device (os error 28)

  When the free-space check sees the shortfall first, the cause reads
  `.../matrix-partials has F bytes free: writing B more would cut into the
  0-byte reserve`. Either way the old matrix stands and the partials are
  removed.
- It rewrites every block on each run and has no resume. With the ksets
  kept, nothing is lost that a rerun cannot write again.
- It saves the matrix first and removes the partials after. If the merge
  or the save fails, the partials are removed and the run reports that
  error. If only the removal fails, the merged matrix is kept, and the run
  still ends with an error and a nonzero exit: the message says the matrix
  was saved and names the folder to remove by hand. A folder that is
  already gone counts as removed.
- There is no lock file. Two runs at once on one species can stop each
  other, with an I/O error or a block check.
- A run that is stopped leaves `matrix-partials/`; the next run with the
  switch removes what it finds there, and a run without it leaves it
  alone.

It refuses inputs the default path accepts. `write_partial` checks each
kset's genome name and digest against `counted.json`, while `build` takes
the names from the kset headers and does not compare digests. A kset that
was replaced after the count therefore stops the switch, naming the
genome, where the default path builds from it. On ksets that match
`counted.json` both paths write the same five files.

Tests in `src/species.rs`, on synthetic cohorts: the five files at widths
64, 128 and 4,096 and at min-support 1 and 2; the same on 128 genomes,
which widths 64 and 128 divide, and on 70 genomes counted at k = 21; one
partial and one result file per block at the expected columns; a run
under `ulimit -Sn 96` where the default path fails with its hint and
blocks of 64 write the default path's files; failures in the first,
second and last block, among them a block file that cannot be created,
that keep the old matrix, leave no partials and name the block; a run
without the switch that leaves `matrix-partials/` alone; a failed removal
that keeps the new matrix and names the folder, and a folder another run
removed first, which counts as removed; a linked
`matrix-partials` refused before `counted.json` is read; and 4,097
genomes refused before any block is written. In `src/main.rs`, a test
runs `grm matrix --column-blocks 64` through the command's own `run`, so
a `run` that dropped the switch would fail.

### Direct `.grk` and `.spss` inputs (`grm matrix` and `grm structure`)

Alongside legacy `.kset` v1 (`GRMKSET1`), `grm matrix` and `grm structure`
read presence-only `.grk` (`GRMKGR1`) tables and checked `.spss` (`GRMSPS1`)
simplitig archives from `species/<slug>/ksets/` for `k = 5..=32` (see
[kcount-formats.md](kcount-formats.md) and
[kcount-archive.md](kcount-archive.md)). Pure `.grk`, pure `.spss`, and
mixed cohorts produce byte-identical `matrix/` files and `structure.json`
outputs to `.kset` v1.

Both commands take `--input-format <auto|kset|grk|spss>` (default `auto`):

- **`auto` (default):** resolves each genome in `counted.json` across
  `.kset`, `.grk`, and `.spss`. Each genome may have at most one supported
  format on disk; if two or more formats exist for the same genome (for
  example, a leftover `.grk` or `.spss` beside `.kset`), the command stops
  and asks for an explicit `--input-format`. Pass `--input-format kset` to
  read `.kset` files past a leftover `.grk` or `.spss` in
  `species/<slug>/ksets/`.
- **Explicit format and magic refusals:** under both `auto` and an explicit
  `--input-format`, each file's 8-byte format magic must match its filename
  extension (`.kset` -> `GRMKSET1`, `.grk` -> `GRMKGR1`, `.spss` ->
  `GRMSPS1`); mismatched files (such as `.spss` bytes named `.grk`, or
  `.grk` bytes named `.spss`) are refused. Counted `.ktab` (`GRMKTB1`),
  positional `.prof.bin` (`GRMPRF1`), and `k > 32` inputs are refused before
  payload decode.
- **Integrity checks against `counted.json`:** whenever any genome in a
  cohort uses `.grk` or `.spss` (including mixed cohorts that end in
  `.kset`), `grm matrix` checks every column against `counted.json` (stored
  32-byte SHA-256 digest and post-decode digest-slot and file-length
  invariance on `.grk`/`.spss`, plus `k`, genome header name with the
  `--name <genome_id>` hint when `"sample"` is seen, and FNV-1a64 digest).
  `grm structure` checks each `.grk` and `.spss` against `counted.json`
  (stored 32-byte SHA-256 digest, post-decode digest-slot and file-length
  invariance, `k`, genome header name with the `--name <genome_id>` hint
  when `"sample"` is seen, and FNV-1a64 digest), while reading its `.kset`
  files as on `main` (checking `k == counted.k` on the confined
  `--disk-sparse` path).
- **`.spss` 64-archive block limit and automatic routing:** expanding `.spss`
  archives holds decoded keys in memory, so a direct merge or column block
  holds at most 64 `.spss` genomes (`SPSS_DIRECT_LIMIT = 64`). Passing
  `--column-blocks` wider than 64 on a block holding more than 64 `.spss`
  genomes (for example, 128 `.spss` genomes at `--column-blocks 128`) is
  refused with the 64-archive direct memory limit message
  (`--column-blocks 64`, at most 64 `.spss` archives per block) before that
  block's archives are expanded. When `--column-blocks`
  is omitted on a cohort of more than 64 genomes that contains at least one
  `.spss` input (even when the cohort ends in `.grk` or `.kset`),
  `grm matrix` automatically routes through 64-genome column blocks
  (`--column-blocks 64`), applying the same symlinked-`matrix-partials` and
  active-`--disk-sparse`-run refusals first.
- **`--disk-sparse` interaction:** `--disk-sparse` conflicts with
  `--input-format` on `grm matrix`, and its `grm structure` path
  (`species::structure_disk_sparse`) reads only `.kset` files (ignoring a
  stray `.grk` beside `.kset` and refusing a `.grk`-only directory with no
  `.kset` files and no cached sketches).
- **`grm structure` cached-sketch rule:** `grm structure` reads each
  genome's k-mer file from `species/<slug>/ksets/` whenever a file of the
  format read is present, and uses the cached sketch in `counted.json` only
  for a genome with no file of the format read.

### Resource model

- Temporary disk: about W x (kset size) for the block being folded, plus
  the partials so far, plus the final matrix. A block's partial is at most
  D_block x (ceil(W/64) x 8 + ~7) bytes for D_block distinct k-mers in the
  block, and less where rows are full. Over the cohort that is about
  n x D x (1/8 + 7/W) bytes when no rows are full.
- Open files: W ksets while writing a partial; n/W partials for the final
  merge.
- Memory: writing a partial is `build` over W genomes (16 B per entry of a
  bucket, a few buckets at once). The final merge decodes one bucket of
  every block: about D_b x (8 + W/8) bytes per block, then the same global
  assembly as `build`.

`ensure_free_space(dir, need, reserve)` provides the caller's pre-count
check on 64-bit Linux (`statvfs` available bytes). `write_partial` checks
its header/table and each encoded chunk against the reserve while writing.
`FeatureMatrix::save_with_reserve` checks the whole save before it writes
or removes matrix files, against the most the save holds at any point, not
its net change. A missing output directory may be created before a refusal.
The merge itself only reads partials; its new output is the subsequent matrix
save.

The peak matters because a save replaces files one at a time. It removes
`matrix.json`, then truncates and rewrites `patterns.bin`, `support.bin`,
`kmer_offsets.bin` and `kmers.bin` in that order, and writes the summary
last. A re-save whose early files grow while a later one shrinks needs
more than its net change partway through: in the review's case, a 3-byte
net change needed 19,607 bytes. At MTB scale, a `patterns.bin` that grows
ahead of a shrinking `kmers.bin` could need gigabytes. The check therefore
uses the largest running total of that order over the files already there,
which for a first save is every byte. File lengths are counted, not
allocated blocks, so block rounding and metadata come out of the reserve.

These checks are best-effort preflights, not space reservations: another
writer, metadata allocation, or delayed allocation can still cause ENOSPC.
Write errors propagate and partial temporaries are cleaned up, but a real
full filesystem and power-loss recovery have not been fault-injected.

`FeatureMatrix::save` and `save_with_reserve` are durable when they return
Ok. Each binary is synced, then the directory, and the summary goes
through a synced temporary, a rename and another directory sync. A newly
created matrix directory has its parent synced too. The output bytes are
unchanged. The save is per file, not a transactional swap of one complete
generation for another: once it starts writing, the old matrix is gone.
`matrix.json` is removed, durably, before any binary is touched, and is
written last. An interrupted or failed save therefore leaves no
`matrix.json`, and `load` refuses the directory until a save succeeds. The
disk-sparse sequence must keep its partials until the save returns Ok, so
that a failed save can be redone from them.

For the stated 4,000-genome budget (about 24 MB per kset, from the 96 GB
estimate), and assuming D_block of 4.4M to 8.8M distinct 31-mers per block
(not measured):

| W | block ksets | all partials, no full rows, D_block 8.8M | peak temp. (excl. matrix) |
|---|---|---|---|
| 1,024 | ~24.6 GB | ~4.6 GB | over budget |
| 256 | ~6.1 GB | ~5.4 GB | ~11.5 GB |
| 128 | ~3.1 GB | ~6.3 GB | ~9.4 GB |

With D_block 4.4M or a high full-row share, the partials shrink
accordingly. Only W of about 256 or below fits the ~14.8 GB headroom, and
only if the final matrix and other outputs fit the rest. That has not been
estimated (see below).

## Evidence

### Tests (`cargo test --locked --offline`, all in `src/matrix.rs`)

Wide key:

- `merge_key_is_packed_exactly_when_the_key_fits_64_bits`: named
  boundaries (k = 31: 4,096 packed, 4,097 / 8,193 / 2^20 wide; k = 32:
  1,024 packed, 1,025 / 8,193 wide; k = 30 at 16,384 / 16,385), every k
  from 5 to 32 against an independently computed inequality, and rejection
  of n = 2^32.
- `supported_cohorts_keep_their_digests_under_both_keys`: SHA-256 digests
  of five saved synthetic matrices (k = 5 to 32, up to 4,096 genomes) were
  recorded with the code before this change and are pinned. The packed
  path and the forced wide key reproduce them byte for byte.
- `k31_merges_at_the_packed_ceiling_of_4096`, `..._past_the_ceiling_at_4097`,
  `k31_merges_8193_genomes`, `k32_merges_at_the_packed_ceiling_of_1024`,
  `..._past_the_ceiling_at_1025`, `k32_merges_4097_genomes`: file-backed
  synthetic cohorts against a plain BTreeMap oracle (patterns, numbering,
  support, k-mer lists, distinct/rare/core counts, genome names and order).
  Cases past 4,096 use only private test entry points. They include k-mers
  at both ends of the value space and at bucket edges, and k-mers private to
  the last genome, whose index needs the top bit. Each also checks that the
  forced wide key and partial path give the same saved bytes, and that
  forcing the packed key past its algorithmic ceiling errors.
- `merges_refuse_more_columns_than_reviewed_unless_a_test_lifts_the_cap`
  proves public stock, partial-write, and partial-merge paths refuse 4,097
  columns before opening inputs, and that a synthetic oversized matrix made
  through private test code is refused by `FeatureMatrix::load`.
- `rejects_no_ksets_and_mixed_k_at_any_size`; `small_and_empty_cohorts_...`
  (k = 5, 7, 31, 32; 1, 2, 3, 64, 65 genomes; full, one empty, all empty;
  min_support 0, 1, 2; packed, wide, and 64-genome partials all agree);
  `duplicate_patterns_merge_across_buckets_under_both_keys`;
  `digest_and_genome_order_do_not_depend_on_scheduling` (`threads_chunk`
  1, 7, 1024; reversed input order); `bucket_merge_past_both_ceilings_...`
  (70,000 genomes in memory, private test code only).

Out-of-core integrity and scaling:

- `partial_receipts_describe_their_blocks`: names, per-column kset digests,
  k-mers, full rows, header totals, bytes and SHA-256 match independent
  counts and the saved receipts. Partial bytes are identical for
  `threads_chunk` 1, 7, 1024. A block of identical genomes stores no rows
  and is more than 32x smaller than its ksets.
- `partials_must_tile_the_columns_in_order_with_one_k`: swapped, missing,
  duplicated, leading-gap and reordered-tail partials are each rejected;
  so are incomplete column lists, an empty list, a block start off a
  64-column boundary, wrong expected-column counts, and an expected k
  outside 5..=32. A k = 32 block among k = 31 blocks is named as stale
  against k = 31, and the first k = 31 block is named against k = 32.
- `partials_are_bound_to_the_expected_k_even_when_every_kset_is_empty`:
  the review's L1 case. Two all-empty k = 31 blocks have the same names and
  digests as the k = 32 ones, yet are refused against k = 32 with the block
  named. Either old block mixed among new ones is named, and rewriting it
  from the current ksets resumes. Same-k all-empty blocks still merge to
  `build`'s matrix at `min_support` 0 and 1, for k = 31 and 32.
- `partial_files_reject_corruption`: bad magic/version, reserved bytes, k,
  bucket width, first column and cap, zero/huge width, k-mer and full-row
  totals, overlong names, bucket counts one more/fewer, trailing padding,
  and six truncation points. It also exercises file/receipt mismatches and
  forged receipts, including a false full-row total.
- `receipts_bind_each_partial_to_its_file_and_columns`: missing, malformed,
  edited, swapped and forged receipts; same-genome but changed-kset file
  replacement; leftover `.part` inputs; successful rewrite; and distinct
  temporary/receipt names for `x.a` and `x.b`.
- `stale_partials_are_refused_after_catalog_or_assembly_changes`: an
  assembly/recount and a catalog replacement invalidate exactly the affected
  columns; failed rewrites cannot resurrect old content; valid rewrites
  again match stock `build`; duplicate expected names are refused.
- `a_kset_that_repeats_a_kmer_is_refused_by_every_path`: the reviewed case
  where g0 repeats v and g1 lacks it is rejected by packed, wide, and
  partial paths and by the shared grouper. The clean two-genome version
  keeps g1's bit clear and agrees with the oracle and stock build.
- `dense_buckets_and_uneven_blocks_match_build_under_any_schedule`: crowded
  buckets with real non-full rows, uneven and short final blocks, write and
  merge chunk sizes 1, 7, and 1024, at `min_support` 0 and 1 (whose
  matrices differ), all compared with packed/wide `build`.
- `free_space_is_measured_and_kept_for_partials_and_saves`: statvfs against
  `df`, reserve refusal before output, a same-size re-save that needs no
  new space, exact first-save accounting, and no summary after a refused
  save. The stale-partial test injects a mid-write free-space failure and
  checks temporary/receipt cleanup and refusal on resume.
- `a_resave_is_checked_against_its_peak_not_its_net_change`: the review's
  M1 shape, where `patterns.bin`, `support.bin` and `kmer_offsets.bin` grow
  before `kmers.bin` shrinks. It runs at the review's sizes (net 3 B, peak
  19,607 B) and 128x larger (net 5 B, peak 2,620,563 B). With free space
  at net + reserve (what the old check required) or at peak + reserve - 1,
  the save is refused, and the old matrix stays loadable and unchanged. At
  peak + reserve it is accepted and saves the new bytes. The reverse
  re-save needs nothing new. A first save still needs every byte and is
  refused one byte short.
- `a_save_is_durable_before_it_returns_and_a_failed_one_leaves_no_summary`:
  records the save's syncs in order: new directories, the summary's
  removal, each binary, the directory, then the summary's temporary and
  its rename. A sync failure injected at each of a re-save's eight steps,
  or while creating a new directory, fails the save and leaves no
  `matrix.json` or `matrix.json.part`, so `load` refuses the directory
  until a save succeeds.
- `a_partial_that_fails_after_its_rename_is_removed_again`: the review's
  L2 case. A sync failure is injected at each of a partial write's five
  sync points, before the rename (cleanup of the retired files, the
  partial) and after it (the rename's directory sync, the receipt, the
  receipt's rename). Each leaves nothing at the block's paths, and a
  rewrite then merges to `build`'s matrix. The review's real failure (the
  receipt's temporary cannot be created) also removes the renamed partial.
  A cleanup whose directory sync fails too names both files to delete. A
  successful write keeps its partial and receipt, and they merge.
- `the_disk_sparse_sequence_makes_the_matrix_build_makes`: the same block
  helper used by `bench_block_case` deletes each synthetic block's ksets,
  leaves only partials/receipts, and matches stock `build`.
- `partials_merge_under_an_open_file_limit_that_stops_build`: reruns the
  test binary under `ulimit -Sn 96`. There, `build` on 200 genomes fails
  with the `ulimit -n` hint and points to `grm matrix --column-blocks 64`,
  a 200-genome `write_partial` fails with a hint to write narrower blocks
  and leaves no file, and 64-genome partials complete. The child's matrix
  digest equals `build`'s digest from the parent, which has no limit.
- `species::sparse_tests`: actual caller tests for stock byte equality,
  ownership of new versus preexisting ksets, exact order/digest binding,
  interrupted and stale resume, orphan and unknown files, mixed-k all-empty
  blocks, exact kset preflights, save failure, saved-digest cleanup gating,
  and structure without ksets. One child runs the wired path under
  `ulimit -Sn 96`; another is killed after partial verification and before
  kset deletion, then resumed to the stock-identical matrix. MTB's current
  probe assays are also shown not to read the deleted ksets.

Tests that hold thousands of ksets open take turns behind a mutex and check
`/proc/self/limits` first. They need a soft open-file limit of at least
8,449; this machine has 10,240. Debug `cargo test --lib matrix::` takes
about 3 minutes on this shared machine, mostly writing and opening small
synthetic ksets.

### Resource benchmark

    cargo test --release --lib matrix::tests::bench_merge_resources -- --ignored --nocapture

Each case runs in a fresh child process under an explicit `ulimit -Sn`
(the cohort plus 64 for `build`, the block width plus 64 for the
out-of-core merge) and `ulimit -Sv` of 4 GiB, so each peak RSS (VmHWM) is
that case's own. These are earlier synthetic measurements, not a biological
run and not a default-resource claim. The ignored benchmark deliberately
uses private test-only uncapped functions and raises fd limits; it was not
rerun after the integrity fixes. It is not a pipeline command or evidence
that production may exceed 4,096 columns. Original benchmark environment:
12-thread WSL2 machine, release build, 2026-10-27. Wall times vary between
runs on this shared machine: a later run measured 0.4 to 1.6 s for the
`files` rows below, with RSS unchanged.

`files`: tiny cohorts merged by `build` (1,024 pooled values, each genome
keeping about half). At this size, per-(genome, bucket) overhead dominates,
not sorting.

| k | n | key | ulimit -n | entries | merge s | peak RSS MiB |
|---|---|---|---|---|---|---|
| 31 | 1,024 | packed | 1,088 | 524,766 | 0.315 | 18.1 |
| 31 | 1,024 | wide | 1,088 | 524,766 | 0.300 | 18.2 |
| 31 | 4,096 | packed | 4,160 | 2,097,546 | 0.887 | 56.4 |
| 31 | 4,096 | wide | 4,160 | 2,097,546 | 0.912 | 56.9 |
| 31 | 4,097 | wide | 4,161 | 2,098,062 | 1.031 | 56.8 |
| 31 | 8,193 | wide | 8,257 | 4,196,107 | 2.590 | 108.5 |
| 32 | 1,024 | packed | 1,088 | 524,164 | 0.298 | 18.4 |
| 32 | 1,025 | wide | 1,089 | 524,674 | 0.267 | 18.2 |
| 32 | 4,097 | wide | 4,161 | 2,098,723 | 0.880 | 57.3 |

`memory`: one bucket in memory at an assumed MTB-like density scaled down
8x (540 values per genome in the bucket, 90% kept), single thread, to
isolate sort-and-group cost per entry.

| k | n | key | entries | ns/entry | peak RSS MiB (setup) |
|---|---|---|---|---|---|
| 31 | 1,024 | packed | 552,470 | 83 | 21.4 (12.5) |
| 31 | 1,024 | wide | 552,470 | 125 | 21.2 (12.4) |
| 31 | 4,096 | packed | 2,211,992 | 78 | 71.1 (36.6) |
| 31 | 4,096 | wide | 2,211,992 | 128 | 71.1 (36.5) |
| 31 | 8,193 | wide | 4,424,289 | 117 | 137.6 (68.8) |
| 32 | 1,024 | packed | 552,616 | 89 | 21.2 (12.5) |
| 32 | 1,024 | wide | 552,616 | 152 | 21.4 (12.6) |
| 32 | 8,193 | wide | 4,424,370 | 135 | 137.5 (68.6) |

The wide key costs about 1.5 to 1.7x the packed key per entry, and both
add the same ~16 B/entry over setup (35 MiB for 2.2M entries, 69 MiB for
4.4M), as modelled.

`blocks`: the disk-sparse sequence above, run end to end. The cohort is
clonal-looking: 4,096 pooled values, nine in ten core (each genome misses
one with the given dropout), the rest in about half the genomes. "All
ksets" is what the stock merge would need on disk at once. "Peak temp." is
the most that existed at once here: one block's ksets plus the finished
partials.

| k | n | W | dropout | ulimit -n | all ksets MiB | peak temp. MiB | partials MiB | full rows | write s | merge s | peak RSS MiB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 31 | 4,097 | 512 | 0.2% | 576 | 162.5 | 22.0 | 1.77 | 14,413 | 1.81 | 0.03 | 14.4 |
| 31 | 8,193 | 1,024 | 0.2% | 1,088 | 325.0 | 44.6 | 3.99 | 7,685 | 3.95 | 0.09 | 21.4 |
| 31 | 8,193 | 1,024 | 0 | 1,088 | 325.4 | 41.5 | 0.85 | 33,382 | 5.19 | 0.04 | 21.0 |
| 31 | 8,193 | 256 | 0.2% | 320 | 325.0 | 13.4 | 3.31 | 74,533 | 4.35 | 0.07 | 17.1 |
| 32 | 4,097 | 1,024 | 0.2% | 1,088 | 167.4 | 43.8 | 2.02 | 5,763 | 2.06 | 0.04 | 20.8 |

On this synthetic data, the partials are 80x to 380x smaller than the
ksets they replace, and peak temporary disk follows the block width. Its
byte equivalence with `build` is established by the tests above, not by
this benchmark.

### Packed path against the code before this change

To check that the shared refactor did not slow the packed path, the code
before this change and the current code were built in scratch copies
outside the repository, with the same benchmark appended.

End to end (`build` on tiny file-backed cohorts: k = 31 at 1,024 / 4,096,
and 2,048 genomes with a 16,384-value pool; k = 32 at 1,024; 7 repeats per
run, old and new interleaved for 3 to 4 rounds at 4 and 12 rayon threads),
both copies produced identical outputs. The timings were dominated by noise
on this shared machine. The new/old ratio of median times ranged from 0.85
to 1.33, and its sign flipped between runs (one run had new slower at 4
threads, the next at 12). These 0.2 to 3 s runs cannot resolve a
difference of a few percent.

In memory, single-threaded, the pre-change bucket merge was copied verbatim
(reading from memory instead of ksets) and timed against the new
`merge_entries` path on identical buckets. There were 15 alternating
rounds per case, two runs, and outputs were asserted equal:

| case | entries | new/old median, run 1 | run 2 |
|---|---|---|---|
| k = 31, 4,096 genomes | 2,211,609 | 0.955 | 1.117 |
| k = 31, 2,048 genomes, 4,000-value pool | 4,096,325 | 1.013 | 0.975 |
| k = 32, 1,024 genomes | 553,115 | 1.021 | 1.034 |
| k = 31, 64 genomes, 20,000-value pool | 640,314 | 1.027 | 0.964 |

That is no consistent slowdown: 6 of 8 ratios are within +/-4%, and the
outlier's run 2 also had the new path's fastest single round (53.5 vs 59.1
ns/entry). A dedicated benchmark on a quiet machine would be needed to rule
out a difference of a few percent.

## What this enables

- Within the reviewed 4,096-column gate, `build` keeps the packed path and
  its bytes wherever that key fits, and can use the wide algorithm when a
  packed ceiling below that gate is crossed (for example k = 32 past 1,024
  genomes). The five pinned supported-cohort digests remain unchanged.
- Private synthetic tests show that the wide and partial algorithms can be
  correct past their old key and fd limits. That is not production
  permission to exceed 4,096 columns.
- `write_partial` + `build_from_partials` provide content-bound, durable,
  resumable building blocks, now called by the opt-in disk-sparse pipeline.
  Their synthetic resource measurements do not prove a real cap-4000 MTB
  merge fits.

## What remains to be proven or built

At minimum:

- **Biological runs.** The small frozen biological pilot of the MTB plan
  passed on 2026-10-29 under the plan's revision 5, and the 6 Nov 2026 run
  built four MTB matrices of 2,000 and 4,000 genomes
  (`scripts/mtb-4k/4k-execution-plan.md`, sections 4 and 5, and
  `scripts/mtb-4k/README.md`, last present in commit `039f071`). That plan
  permits no 8k stage, and no 8k resource claim is established.
- **Other probe panels.** Count caches and structure are handled: a sparse
  count stores the bottom-sketch with each kset digest, and structure rereads a
  real kset when present but uses that bound sketch after sparse deletion.
  Every current MTB assay reports unsupported before reading ksets. Other
  species with kset-backed probe assays stop with an explicit error instead
  of an unbounded recount; a reviewed probe cache is still needed before
  sparse mode can run those species end to end.
- **Downstream review before any cap lift.** `Dataset::project`, learners,
  annotation, and reports were not reviewed or tested past 4,096 columns.
  Lifting the gate requires an explicit reviewed code change and downstream
  evidence, not a test helper, benchmark flag, or larger `ulimit`.
- **Real-data measurements.** The MTB plan's section 3 gives an earlier
  run's measured matrix stage (its section 5 result file): 57 min 10 s for four
  matrices with their checks and the duplicate screen, a
  peak disk growth of 6,226,591,744 B during the full matrix, and a kept
  full matrix of 367,757,922 B. Distinct k-mers per block, full-row share
  and partial size on real MTB ksets are not recorded here. The disk table
  above rests on assumed D_block values; the old synthetic block benchmark
  was not rerun after these integrity changes.
- **Final matrix size.** `patterns.bin` is n_patterns x ceil(n/64) x 8
  bytes and `kmers.bin` is 8 B per kept k-mer. How many patterns and kept
  k-mers real 4k or 8k MTB data gives is unknown, so the matrix's own disk
  and RAM, which must also fit the headroom, are not estimated.
- **Runtime and memory at real scale.** Benchmarked buckets reach 4.4M
  entries; a real 8k `build` bucket could be much larger. Sort cost, memory
  bandwidth across concurrent buckets, kset I/O, and partial merge runtime
  are extrapolated, not measured. The earlier 120 to 140 ns/entry synthetic
  wide-key figures and 16 B x T_b per concurrent bucket are not real-data
  guarantees. An 8,193-input stock build additionally needs more than 8,192
  available fds plus headroom, deliberate limit changes, and downstream
  review; it does not work under the pipeline defaults.
- **Failure evidence.** Tests inject free-space exhaustion, corrupt or
  stale files, a blocked receipt, and a failure at every sync point of a
  partial write and a matrix save. Those sync failures come from a test
  hook called just before each sync, not from a real fsync error. A wiring
  test kills a child after a verified partial and before kset deletion, then
  resumes to the stock-identical matrix. The tests do not fill a real
  filesystem, kill a process in the middle of a partial write, or verify
  power-loss recovery on the deployment filesystem. fsync and directory-sync
  behavior therefore remains a deployment validation item.
