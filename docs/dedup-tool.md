# Cross-database deduplication tool (`grm dedup`)

`grm dedup` builds compact versioned reference indices (`grm-dedup-index-v1`) and screens external or newly acquired genome batches against one or more reference indices, while performing within-batch connected-component deduplication and longitudinal patient grouping.

## Epistemic scope and limits

Every screen summary written by `grm dedup screen` carries two explicit status fields:

- `claim_scope`: a structured object naming `queries_screened`, `reference_records_checked`, and `checks_run` (each executed check with its exact `queries_covered` and `references_covered` counts). It records only what ran and what counts it covered, and gives no overlap verdict in any summary.
- `sealed_set_status`: `"unqueried_unknown"`

Deduplication cannot prove absolute absence of overlap across all public and private databases. In particular:

- **Unopened sealed records are never queried by default.** Screening checks only the reference indices explicitly passed via `--reference`. Every file path opened from metadata/query rows or derived from `genome_id` must resolve inside an explicitly supplied directory flag (`--fasta-dir`, `--sketches-dir`, `--query-fasta-dir`, or `--query-sketches-dir`); absolute paths, `..` traversal components, path separators in `genome_id`, missing directory flags, and symlinks leaving the named directory are refused before opening.
- **Accession gaps make metadata overlap counts lower bounds.** Reference and query isolates without valid assembly, BioSample, or SRA accessions cannot be linked by accession alone (`ACCESSION_GAP` is counted for both references and queries). Tokens that fail strict per-field prefix and digit-shape checks (bare numbers, short numbers, or cross-field prefixes such as project/study accessions in the run field) are rejected and counted under `malformed_accessions` / `malformed_query_accessions`.
- **Missing sequences prevent clean certification.** Only a FASTA file or a non-empty `sketch_k21` counts as a sequence fingerprint capable of ruling out near duplicates. Queries carrying only exact digests (`assembly_sha256`, `sha256_k31`, or `fnv64_k31` without a FASTA or non-empty `sketch_k21`) can still be excluded as `EXACT_ASSEMBLY` or `EXACT_KSET` when an exact digest matches, and otherwise go to `UNRESOLVED_OVERLAP` (`missing_sequence_fingerprint`) rather than `certified_clean`.
- **Study overlap is not isolate identity.** Sharing a BioProject (`SHARED_BIOPROJECT`) or publication (`SHARED_PMID`) is tagged separately and never conflated with isolate duplication.
- **Close relatedness is not same-specimen identity.** Genomic near-duplicates are separated from close relatives using a sketch error band around both cut-offs. The built-in cut-offs (`0.0005` and `0.001`) are **unvalidated defaults**; sourcing validated species-specific cut-offs on real records requires a separate approved protocol fixed by a ruling first.

## In-memory FASTA fingerprinting

`grm::kset::fingerprint_fasta(path, k_digest, k_sketch, sketch_size)` reads plain or gzip-compressed FASTA assemblies in memory without writing `.kset` files. It holds one genome's distinct `k_digest`-mers and normalized contigs in memory while sorting and hashing (measured peak RSS on one synthetic 40 Mb genome under `grm dedup index --threads 1`: `671,812 KB`, or `656.1 MiB`, in `3.47 s`), computing:

| Field | Definition |
| --- | --- |
| `fnv64_k31` | 16-char lowercase hex FNV-1a64 over sorted mixed canonical `k_digest`-mers (default `k_digest = 31`), matching `kset::digest` and `counted.json` `kset_digest`. |
| `sha256_k31` | 64-char lowercase hex SHA-256 over sorted mixed canonical `k_digest`-mers encoded as little-endian `u64` bytes, eliminating 64-bit FNV collision risk. |
| `assembly_sha256` | 64-char lowercase hex SHA-256 over strand-canonical uppercase `ACGTN` contig sequences sorted lexicographically and length-delimited (`GRM-ASM-V1`). Invariant to FASTA headers, line wrapping, base case, contig order, and contig strand, while staying distinct from canonical k-mer-set identity (for example, when a contig is duplicated or split). |
| `n_kmers`, `contigs`, `bp` | Distinct canonical `k_digest`-mer count, contig count, and assembly base-pair length. |
| `sketch_k21` | Bottom-`sketch_size` MinHash sketch at `k_sketch` (default `k_sketch = 21`, `sketch_size = 1000`), matching `species-check/sketches/*.json` (verified directly against `species_check::sketch_fasta` on synthetic multi-contig FASTAs including ambiguous bases). |
| `sketch_k31` | Optional bottom-`sketch_size` MinHash sketch at `k_digest`. |

## Building a reference index (`grm dedup index`)

`grm dedup index` builds a deterministic versioned index directory containing `records.jsonl` and `manifest.json` (`schema: "grm-dedup-index-v1"`), pinned by `records_bytes`, `records_sha256`, and `index_sha256`. It reads metadata files strictly read-only and never modifies `bvbrc/genomes.jsonl`. Records are sorted by `genome_id`, fingerprinted in bounded batches (`256` records per batch), written directly to `records.jsonl` while updating the SHA-256 receipt, and released before the next batch so peak memory stays bounded across thread counts.

```sh
grm dedup index \
  --metadata data/bvbrc/genomes.jsonl \
  --provenance data/bvbrc/genome_provenance.jsonl \
  --counted data/species \
  --sketches-dir data/species-check/sketches \
  --source-label bvbrc-rev14 \
  --out /path/outside/repo/dedup-ref/bvbrc-rev14
```

Optional inputs:

- `--metadata <PATH>` (repeatable): genome metadata JSONL files (for example `bvbrc/genomes.jsonl`).
- `--provenance <PATH>`: sidecar provenance JSONL (`genome_provenance.jsonl`) carrying `biosample_accession`, `assembly_accession`, `sra_accession`, `bioproject_accession`, `strain`, `pmid`/`publication`, and `subject_id` without altering `genomes.jsonl`.
- `--genome-ids <PATH>`: optional allowlist of genome ids to index.
- `--fasta-dir <DIR>`: directory of FASTA assemblies fingerprinted in memory via `kset::fingerprint_fasta`. Any explicit `fasta_path` in metadata must be relative and resolve inside `--fasta-dir`.
- `--counted <PATH>` (repeatable): `counted.json` file(s) or a `species/` directory holding `*/counted.json`. When both `--fasta-dir` and `--counted` are provided, `fnv64_k31` is checked against `counted.json` `kset_digest`.
- `--sketches-dir <DIR>`: existing `species-check/sketches/` directory of `<id>.json` sketches (`k = 21`, `s = 1000`).
- `--threads <N>`: optional Rayon worker thread count (defaults to the global Rayon pool / `RAYON_NUM_THREADS`).

On every `grm dedup screen` run, `load_index` checks path containment of `records_file`, reads `records.jsonl` line-by-line, and verifies `manifest.json` schema, exact `records_bytes`, `records_sha256`, `index_sha256`, and exact record count before screening.

## Screening a query batch (`grm dedup screen`)

```sh
grm dedup screen \
  --reference /path/outside/repo/dedup-ref/bvbrc-rev14 \
  --query /path/outside/repo/external/queries.jsonl \
  --query-fasta-dir /path/outside/repo/external/fasta \
  --synonym-map /path/outside/repo/external/synonyms.tsv \
  --thresholds /path/outside/repo/external/thresholds.json \
  --out /path/outside/repo/external/dedup-screen
```

### Identity and overlap layers

Each query record in `decisions.jsonl` reports every matching layer independently:

1. **Accession and alias normalization (`D1`, `D2`, `STRAIN`):**
   - Whole values and delimited segments are checked against the missing-value placeholder set before whitespace splitting so multi-word placeholders (such as `"not available"`, `"not applicable"`, `"not collected"`, `"not determined"`, `"no data"`, `"?"`, `"--"`, `"n.a."`, `"UNKNOWN"`) never turn into tokens.
   - Each non-placeholder accession token is validated against its field's allowed prefix and digit-count shape (`GCA_`/`GCF_` with 9 to 12 digits plus optional `.version` for assembly; `SAMN`/`SAMD` 8 to 12 digits, `SAME[AGC]?`/`SRS`/`ERS`/`DRS` 6 to 12 digits for BioSample; `SRR`/`ERR`/`DRR`/`SRX`/`ERX`/`DRX`/`SRS`/`ERS`/`DRS` 6 to 12 digits for SRA, rejecting project/study `PRJ*`/`SRP`/`ERP`/`DRP` and submission `SRA`/`ERA`/`DRA` prefixes; `PRJ[NED][AB]` 4 to 12 digits or `[SED]RP` 6 to 12 digits for BioProject/study; 5 to 12 digits for PMID). Rejected non-placeholder tokens are counted under `malformed_accessions` / `malformed_query_accessions`.
   - Assembly keys (`D1`) map valid `GCA_`/`GCF_` accessions to their numeric core (`ASM:<digits>`, ignoring prefix and `.version`).
   - BioSample and SRA/ENA/DDBJ keys (`D2`) resolve alias equivalence classes loaded from `--synonym-map` (TSV or JSONL linking `SAMEA`<->`ERS`, `SAMN`<->`SRS`, `SAMD`<->`DRS`, run-to-sample links `ERR`/`SRR`/`DRR` <-> BioSample, and `PRJEB`<->`ERP` / `PRJNA`<->`SRP` study aliases).
   - Strain keys (`STRAIN`) uppercase with collapsed whitespace and match only within the same normalized two-word species (two non-placeholder alphabetic words, rejecting one-word names and genus-only placeholders like `Genus sp.`). A strain-only match without accession or sequence identity is routed to `UNRESOLVED_OVERLAP` (`strain_only_reference_match`), never `C4_ref_metadata`, and is counted separately in `layer_counts.STRAIN_ref_only`.
2. **Normalized assembly content (`EXACT_ASSEMBLY`):** exact `assembly_sha256` match against a reference record.
3. **Canonical k-mer-set identity (`EXACT_KSET`):** matches on `sha256_k31` when both query and reference carry it (rejecting any 64-bit FNV collision where `fnv64_k31` agrees but `sha256_k31` differs), or on `fnv64_k31` with `n_kmers` and optional `sketch_k31` consistency when one side came from `counted.json`.
4. **Genomic Mash distance (`NEAR_DUP`, `CLOSE_RELATIVE`, and `CUTOFF_ERROR_BAND`):**
   - `SketchIndex` builds an inverted posting index over the lowest `index_hashes` (default 64) values of each reference bottom-`s` sketch and expands its candidate search radius via `search_max_distance(close_relative_threshold, k_sketch, sketch_size, z)` (at `k = 21`, `s = 1000`, `t_close = 0.001`, `z = 3.5`: search radius `0.001557`) so no pair inside either cut-off's error band is pruned before evaluation.
   - For each candidate pair with `shared` matching hashes out of `seen` union hashes (when subsampled, `seen == sketch_size`), `mash_distance_band` computes the Wilson score confidence interval `[J_lo, J_hi]` at `z = 3.5` (`SKETCH_ERROR_BAND_Z = 3.5`) and maps it monotonically to `[distance_lo, distance_hi]`:
     - Clear near duplicate (`NEAR_DUP` / `D3_mash_near_dup`): `(mash_distance == 0.0 && mash_distance <= near_dup_threshold)` or `distance_hi <= near_dup_threshold`.
     - Near-duplicate cut-off error band (`CUTOFF_ERROR_BAND` -> `UNRESOLVED_OVERLAP`, `near_dup_cutoff_error_band`): `distance_lo <= near_dup_threshold < distance_hi`.
     - Clear close relative (`CLOSE_RELATIVE`): `distance_lo > near_dup_threshold` and `distance_hi <= close_relative_threshold`.
     - Close-relative cut-off error band (`CUTOFF_ERROR_BAND` -> `UNRESOLVED_OVERLAP`, `close_relative_cutoff_error_band`): `distance_lo <= close_relative_threshold < distance_hi`.
     - Clear non-match: `distance_lo > close_relative_threshold`.
   - When both sketches hold complete k-mer sets (`seen < sketch_size`), sampling variance is zero and `[distance_lo, distance_hi]` collapses to `[mash_distance, mash_distance]`.
5. **Within-batch connected components (`D4_within_batch_dup`):**
   - Surviving queries are linked via Union-Find across normalized/alias-resolved assembly accessions, BioSample/SRA accessions, exact `assembly_sha256`, exact k-mer digest, and within-batch Mash distance `<= min(near_dup_a, near_dup_b)`.
   - Each component elects the deterministic smallest `genome_id` under R0 `(taxon, suffix)` / lexicographical order as representative and excludes the remaining members (`components.json`).
6. **Longitudinal patient grouping (`subject_id`):**
   - Serial isolates sharing a normalized `subject_id` are grouped in `subject_groups.json` and share `split_group_id: "subject:<id>"` so downstream splits keep serial patient samples together without collapsing distinct serial isolates as `D4`.
   - A query sharing `subject_id` with a reference genome is flagged as `UNRESOLVED_OVERLAP` (`shared_subject_with_reference`).
7. **Unresolved overlap gating (`UNRESOLVED_OVERLAP`):**
   - Surviving representatives are excluded from `certified_clean` as `UNRESOLVED_OVERLAP` when they lack a non-empty `sketch_k21` (`missing_sequence_fingerprint`), match a reference only on same-species strain (`strain_only_reference_match`), sit inside the Wilson sketch error band of `near_dup_threshold` (`near_dup_cutoff_error_band`) or `close_relative_threshold` (`close_relative_cutoff_error_band`), share a reference `subject_id`, fall in `CLOSE_RELATIVE` with missing query accessions (`missing_accessions_with_close_relative`) or against an unaccessioned reference (`close_relative_to_unaccessioned_reference`), or have missing accessions against a metadata-only reference index.
8. **Study-overlap tagging (`SHARED_BIOPROJECT`, `SHARED_PMID`):**
   - Tagged independently on each decision (after `--synonym-map` study alias resolution) without excluding distinct isolates or conflating study overlap with isolate identity.

### Measured cut-off error band on synthetic walks (`k = 21`, `s = 1000`, `z = 3.5`)

On synthetic substitution walks moving 1 distinct base substitution per step away from a reference copy under the unvalidated default cut-offs (`0.0005` and `0.001`), the Wilson score error band at `z = 3.5` spans `6..37` mismatches (`d` in `[0.000143, 0.000906]`) around `0.0005` and `20..63` mismatches (`d` in `[0.000483, 0.001586]`) around `0.001`, producing `0` miscalls across all 4 walks:

| Synthetic walk | Steps | Exact | Near dup (`D3`) | `UNRESOLVED_OVERLAP` (`near_dup` band) | `UNRESOLVED_OVERLAP` (`close_rel` band) | Clean (no call) | True crossings | Miscalls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 40,000 bp, seed 1 | 80 | 0 | 1 to 5 | 6 to 41 | 42 to 70 | 71 to 80 | 20 and 40 | 0 |
| 40,000 bp, seed 2 | 80 | 0 | 1 to 2 | 3 to 45 | 46 to 63 | 64 to 80 | 20 and 40 | 0 |
| 40,000 bp, seed 3 | 80 | 0 | 1 to 9 | 10 to 38 | 39 to 63 | 64 to 80 | 20 and 40 | 0 |
| 500,000 bp, seed 4 | 800 | 0 | 1 to 21 | 22 to 412 | 413 to 761 | 762 to 800 | 250 and 500 | 0 |

Across 1,000 independent synthetic 40,000 bp pairs per cohort under the unvalidated defaults (`0.0005`, `0.001`):

- 1,000 close relatives (true distance `0.00075`, 30 substitutions): `0` called `D3_mash_near_dup`, `0` certified clean untagged, `1,000` routed to `UNRESOLVED_OVERLAP`.
- 1,000 near copies at true distance `0.00030` (12 substitutions): `7` called `D3_mash_near_dup`, `993` routed to `UNRESOLVED_OVERLAP`, `0` certified clean.
- 1,000 near copies at true distance `0.00045` (18 substitutions): `0` certified clean (`1,000` routed to `UNRESOLVED_OVERLAP`).
- 1,000 clear 1-SNP near duplicates (true distance `0.000025`, 1 substitution): `993` called `D3_mash_near_dup`, `7` routed to `UNRESOLVED_OVERLAP`, `0` certified clean.

### Measured memory and scale (`100,000` synthetic records)

Measured in WSL Ubuntu 24.04 on 100,000 synthetic 6,000 bp references and 500 synthetic queries (150 near copies, 150 close relatives, 200 distant genomes) under an explicit 8 GiB virtual memory cap (`RLIMIT_AS = 8 GiB`):

| Workload | Threads | Wall time | Peak RSS | Memory per record | Result |
| --- | --- | --- | --- | --- | --- |
| `grm dedup index`, 1 genome x 40 Mb | 1 | 3.47 s | 671,812 KB (656.1 MiB) | 656.1 MiB / genome | exit 0 |
| `grm dedup index`, 100,000 x 6,000 bp | 1 | 63.55 s | 164,176 KB (160.3 MiB) | 1.64 KB / record | exit 0, `records.jsonl` = 3,210,614,486 B |
| `grm dedup index`, 100,000 x 6,000 bp | 4 | 26.12 s | 164,128 KB (160.3 MiB) | 1.64 KB / record | exit 0, bytes identical to 1 thread |
| `grm dedup index`, 100,000 x 6,000 bp | 8 | 20.86 s | 164,176 KB (160.3 MiB) | 1.64 KB / record | exit 0, bytes identical to 1 thread |
| `grm dedup screen`, 100,000 refs x 500 queries | 1 | 19.36 s | 2,297,724 KB (2,243.9 MiB) | 22.98 KB / ref record | exit 0 |
| `grm dedup screen`, 100,000 refs x 500 queries | 8 | 19.89 s | 2,297,356 KB (2,243.5 MiB) | 22.97 KB / ref record | exit 0, 4 of 4 files identical to 1 thread; 0/150 near copies clean, 0/150 close relatives miscalled, 200/200 distant clean |

### Species-specific thresholds (`--thresholds`)

`--thresholds <json>` accepts a `grm-dedup-thresholds-v1` document mapping normalized species slugs (or two-word species names) to `(near_dup_threshold, close_relative_threshold)` pairs. The values `0.0005` and `0.001` below are **unvalidated defaults**; sourcing validated species-specific cut-offs on real records requires a separate approved protocol fixed by a ruling first:

```json
{
  "schema": "grm-dedup-thresholds-v1",
  "default": {
    "near_dup_threshold": 0.0005,
    "close_relative_threshold": 0.001,
    "basis": "unvalidated default fallback when species override is absent"
  },
  "species": {
    "escherichia_coli": {
      "near_dup_threshold": 0.0005,
      "close_relative_threshold": 0.0015,
      "basis": "unvalidated example override; source validated cut-offs via an approved protocol"
    },
    "mycobacterium_tuberculosis": {
      "near_dup_threshold": 0.0001,
      "close_relative_threshold": 0.0005,
      "basis": "unvalidated example tighter override for a clonal species"
    }
  }
}
```

### Funnel codes and outputs

`grm dedup screen` writes four deterministic files under `--out`: `summary.json`, `decisions.jsonl`, `components.json`, and `subject_groups.json`.

**ID-bearing output files and repository hygiene:** Six output files written by the deduplication tools hold genome or accession identifiers:

1. Index `records.jsonl` (`grm dedup index`)
2. Screen `decisions.jsonl` (`grm dedup screen`)
3. Screen `components.json` (`grm dedup screen`)
4. Screen `subject_groups.json` (`grm dedup screen`)
5. Portal normalizer `.jsonl` (`scripts/dedup/portals.py --out`)
6. Portal normalizer synonym `.tsv` (`scripts/dedup/portals.py --synonym-out`)

Command status and error messages can also print an identifier or file path. Keep all generated outputs, indices, screen reports, portal tables, and command logs outside the repository and never commit them.

In `summary.json`, the sequential exclusion stages partition `total_queries` exactly:

```text
total_queries
  = C4_ref_metadata
  + EXACT_ASSEMBLY
  + EXACT_KSET
  + D3_mash_near_dup
  + D4_within_batch_dup
  + UNRESOLVED_OVERLAP
  + certified_clean
```

| Funnel / tag code | Meaning |
| --- | --- |
| `total_queries` | Distinct query `genome_id`s screened. |
| `C4_ref_metadata` | Excluded at stage 1 by reference accession metadata (`D1` or `D2`). |
| `D1_ref_assembly` | Queries matching a reference assembly key (`GCA_`/`GCF_` core or assembly alias). |
| `D2_ref_biosample_sra` | Queries matching a reference BioSample, SRA run/experiment/sample, or INSDC/ENA alias. |
| `EXACT_ASSEMBLY` | Remaining queries excluded at stage 2 by exact `assembly_sha256`. |
| `EXACT_KSET` | Remaining queries excluded at stage 3 by exact canonical k-mer-set digest (`sha256_k31` or verified `fnv64_k31`). |
| `D3_mash_near_dup` | Remaining queries excluded at stage 4 as unambiguous genomic near-duplicates (`distance_hi <= near_dup_threshold`, or exact distance `0.0 <= near_dup_threshold`). |
| `CLOSE_RELATIVE` | Non-exclusive count of queries with an unambiguous reference hit above the `near_dup_threshold` band and with `distance_hi <= close_relative_threshold`. |
| `D4_within_batch_dup` | Non-representative members of within-batch connected components excluded at stage 5. |
| `UNRESOLVED_OVERLAP` | Remaining queries excluded at stage 6 because sequence checks were absent, a strain-only reference match occurred, a sketch distance fell inside a cut-off error band, or close-relative/patient overlap could not be resolved. |
| `SHARED_BIOPROJECT` | Non-exclusive count of queries sharing a BioProject or study alias with a reference genome. |
| `SHARED_PMID` | Non-exclusive count of queries sharing a publication PMID with a reference genome. |
| `ACCESSION_GAP` | Non-exclusive count of queries lacking valid assembly, BioSample, and SRA accessions. |
| `certified_clean` | Queries surviving all exclusion stages (`claim_scope` lists only the checks that ran and the counts each covered). |

Marginal (non-exclusive) hit totals for every layer (including `CUTOFF_ERROR_BAND` and `STRAIN_ref_only`) are reported separately in `summary.json` under `layer_counts`, and review/study tags within `certified_clean` alone are reported under `certified_clean_tags`. Per-query review tags are recorded under `review_tags` in `decisions.jsonl`.

## External portal metadata normalizers (`scripts/dedup/portals.py`)

`scripts/dedup/portals.py` uses only the Python standard library to convert public AMR portal exports (TSV, CSV, or JSONL, plain or `.gz`, including multi-row per-antibiotic AST tables) into canonical `grm dedup` query JSONL and INSDC/ENA/NCBI synonym TSV files:

| `--portal` | Source portal | Extracted alias links |
| --- | --- | --- |
| `ebi_amr` (`cabbage`) | EMBL-EBI AMR Portal / CABBAGE | `SAMEA`<->`ERS`, `ERR`/`SRR`<->BioSample, `PRJEB`<->`ERP` |
| `cryptic` | CRyPTIC *Mycobacterium tuberculosis* compendium | `BIOSAMPLE`<->`ENA_SAMPLE`, `ENA_RUN`<->sample, `BIOPROJECT`<->`ENA_STUDY`, `SITEID:SUBJID` patient grouping |
| `ncbi_pd` (`narms`) | NARMS / NCBI Pathogen Detection | `SAMN`<->`SRS`, `SRR`<->`SAMN`, `GCA_`<->`GCF_`, `PRJNA`<->`SRP` |
| `enterobase` | EnteroBase strain/assembly tables | `Sample ID`<->`Secondary Sample Accession`, `Accession`<->sample, `Project ID`<->`Study Accession` |
| `pubmlst` | PubMLST isolate tables | `biosample_accession`<->`ena_sample`, `ena_run_accession`<->sample, `GCA_`<->`GCF_`, `bioproject_accession`<->`ena_study` |

Key safety guarantees of `scripts/dedup/portals.py`:

- **Quoting disabled for tab-separated files:** TSV inputs are parsed with `csv.QUOTE_NONE` so stray `"` characters never swallow rows.
- **Per-file and total row accounting:** Every input file reports `rows_in`, `rows_out`, `rows_merged`, and `rows_refused` and fails with exit code `2` if `rows_in != rows_out + rows_merged + rows_refused`.
- **Conflicting rows refused:** Compatible repeated rows for one `genome_id` (such as multi-row AST exports) merge and increment `rows_merged`. Rows for one `genome_id` with conflicting non-empty `species`, `strain`, `subject_id`, or `fasta_path` are all refused and counted in `rows_refused` so conflicting metadata is never silently dropped.
- **PubMLST database namespacing and numeric IDs:** PubMLST `genome_id` values include the database name (`pubmlst:<db>:<id>`, taken from the `database`/`db`/`scheme` column, `--pubmlst-db`, or a unique per-input-file stem) so rows from two PubMLST databases never collide. Any PubMLST row lacking a numeric `id` is refused (`rows_refused`).
- **Clean exit-code-2 errors without tracebacks:** Invalid UTF-8 bytes (naming the file and byte offset) and missing or unrecognized headers across all 5 portals (including EnteroBase) print one error line to stderr and exit with code `2`.

Example conversion and synonym merging (writing outputs outside the repository):

```sh
python3 -I scripts/dedup/portals.py \
  --portal ebi_amr \
  --input /path/outside/repo/ebi_amr_export.tsv.gz \
  --out /path/outside/repo/external/ebi_queries.jsonl \
  --synonym-out /path/outside/repo/external/ebi_synonyms.tsv

python3 -I scripts/dedup/portals.py \
  --merge-synonyms /path/outside/repo/external/ebi_synonyms.tsv /path/outside/repo/external/ncbi_synonyms.tsv \
  --synonym-out /path/outside/repo/external/all_synonyms.tsv
```

Unit tests for the portal normalizers live in `tests/dedup_portals` (all inputs generated synthetically at runtime from a seeded generator):

```sh
python3 -I -B -W error -m unittest discover -s tests/dedup_portals -t . -v
```
