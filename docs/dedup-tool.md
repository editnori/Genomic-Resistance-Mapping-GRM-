# Cross-database deduplication tool (`grm dedup`)

`grm dedup` builds compact versioned reference indices (`grm-dedup-index-v1`) and screens external or newly acquired genome batches against one or more reference indices, while performing within-batch connected-component deduplication and longitudinal patient grouping.

## Epistemic scope and limits

Every screen summary written by `grm dedup screen` carries two explicit status fields:

- `claim_scope`: a structured object naming `queries_screened`, `reference_records_checked`, and `checks_run` (each executed check with its exact `queries_covered` and `references_covered` counts). It records only what ran and what counts it covered, and gives no overlap verdict in any summary.
- `sealed_set_status`: `"unqueried_unknown"`

Deduplication cannot prove absolute absence of overlap across all public and private databases. In particular:

- **Unopened sealed records are never queried by default.** Screening checks only the reference indices explicitly passed via `--reference`. Every file path opened from metadata/query rows, derived from `genome_id`, or discovered under `--reference` (`manifest.json` and `records_file`) or `--counted` (`counted.json` and child `<dir>/counted.json`) must resolve inside its explicitly supplied directory flag (`--fasta-dir`, `--sketches-dir`, `--query-fasta-dir`, `--query-sketches-dir`, `--reference`, or `--counted`); absolute paths, `..` traversal components, path separators in `genome_id`, missing directory flags, and symlinks leaving the named directory are refused before opening.
- **Accession gaps make metadata overlap counts lower bounds.** Reference and query isolates without valid assembly, BioSample, or SRA accessions cannot be linked by accession alone (`ACCESSION_GAP` is counted for both references and queries). Tokens that fail strict per-field prefix and digit-shape checks (bare numbers, short numbers, or cross-field prefixes such as project/study accessions in the run field) are rejected and counted under `malformed_accessions` / `malformed_query_accessions`.
- **Missing sequences prevent clean certification.** Only a FASTA file or a non-empty `sketch_k21` counts as a sequence fingerprint capable of ruling out near duplicates. Queries carrying only exact digests (`assembly_sha256`, `sha256_k31`, or `fnv64_k31` without a FASTA or non-empty `sketch_k21`) can still be excluded as `EXACT_ASSEMBLY` or `EXACT_KSET` when an exact digest matches, and otherwise go to `UNRESOLVED_OVERLAP` (`missing_sequence_fingerprint`) rather than `certified_clean`.
- **Study overlap is not isolate identity.** Sharing a BioProject (`SHARED_BIOPROJECT`) or publication (`SHARED_PMID`) is tagged separately and never conflated with isolate duplication.
- **Close relatedness is not same-specimen identity.** Genomic near-duplicates are separated from close relatives using a Wilson score sketch error band around both cut-offs. The built-in cut-offs (`0.0005` and `0.001`) and `z = 3.5` are **unvalidated defaults**; sourcing validated species-specific cut-offs on real records requires a separate approved protocol fixed by a ruling first. Under the default `1,000`-hash `k = 21` sketch at `z = 3.5`, a `NEAR_DUP` (`D3_mash_near_dup`) call requires `4` or fewer differing hashes (`0..=4` out of `1,000`), no pair is called `CLOSE_RELATIVE` because the two cut-off bands overlap, `5` to `62` differing hashes go to `UNRESOLVED_OVERLAP`, and `63` or more differing hashes stay clean.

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
3. **Canonical k-mer-set identity (`EXACT_KSET`):** matches on `sha256_k31` when both sides carry it (rejecting any 64-bit FNV collision where `fnv64_k31` agrees but `sha256_k31` differs), or on `fnv64_k31` with `n_kmers` and optional `sketch_k31` consistency when one side came from `counted.json`. Both the reference exact-kset check (`RefTables::match_query`) and the within-batch exact-kset check (`build_within_batch_components`) compare only the shorter length (shared prefix) of the two sorted `sketch_k31` arrays when both sides carry one, and refuse an empty `sketch_k31` on a side counting more than `0` k-mers or paired with a non-empty sketch. Index building (`grm dedup index`) and screening (`grm dedup screen`) each stop with an error before any match when any input record (`counted.json`, metadata row, reference index record, or query) carries an empty `sketch_k31` with `n_kmers > 0`, while `k31_sketches_agree` keeps the empty-sketch refusal as a guard. Index building and screening each also stop with an error before any match when any input record (metadata row, reference index record, or query) carries a k-mer digest (`fnv64_k31`, its alias `kset_digest`, or `sha256_k31`) beside an empty `sketch_k31` and no `n_kmers`.
4. **Genomic Mash distance (`NEAR_DUP`, `CLOSE_RELATIVE`, and `CUTOFF_ERROR_BAND`):**
   - `SketchIndex` computes the exact minimum shared hash count `min_shared` directly from `mash_distance_band` over the active cut-offs and sketch size (for both reference screening and within-batch candidate search). When `min_shared >= 1`, it grows the indexed prefix to `prefix_len = (max_mismatches + 1).min(sketch_size)` lowest hashes (floored by `--index-hashes`, default `64`) and sets the candidate search radius via `search_max_distance` from `mash_distance_band` (at `k = 21`, `s = 1,000`, `t_close = 0.001`, unvalidated default `z = 3.5`: `min_shared = 938`, `max_mismatches = 62`, search radius `0.001548`), guaranteeing by the pigeonhole principle that zero pairs inside either cut-off's error band are skipped. When `min_shared == 0` (even `0` shared hashes sits inside the band) or a query needs a wider prefix than built, candidate search falls back to comparing every reference (or within-batch survivor) directly; sketches shorter than `prefix_len` are also checked directly. Posting index size scales linearly with `prefix_len` (`64` hashes/genome at default `s = 1,000` / `0.001` where the exact minimum required prefix is `63`, `87` hashes/genome at `s = 1,000` / `0.0015`, and `113` hashes/genome at `s = 2,000` / `0.001`), while full-scan fallback costs `O(N_ref)` comparisons per query (or `O(N_batch)` per survivor within-batch) only when triggered.
   - For each candidate pair with `shared` matching hashes out of `seen` union hashes (when subsampled, `seen == sketch_size`), `mash_distance_band` computes the Wilson score confidence interval `[J_lo, J_hi]` at the unvalidated default `z = 3.5` (`SKETCH_ERROR_BAND_Z = 3.5`) and maps it monotonically to `[distance_lo, distance_hi]`:
     - Clear near duplicate (`NEAR_DUP` / `D3_mash_near_dup`): `(mash_distance == 0.0 && mash_distance <= near_dup_threshold)` or `distance_hi <= near_dup_threshold`.
     - Near-duplicate cut-off error band (`CUTOFF_ERROR_BAND` -> `UNRESOLVED_OVERLAP`, `near_dup_cutoff_error_band`): `distance_lo <= near_dup_threshold < distance_hi`.
     - Clear close relative (`CLOSE_RELATIVE`): `distance_lo > near_dup_threshold` and `distance_hi <= close_relative_threshold`.
     - Close-relative cut-off error band (`CUTOFF_ERROR_BAND` -> `UNRESOLVED_OVERLAP`, `close_relative_cutoff_error_band`): `distance_lo <= close_relative_threshold < distance_hi`.
     - Clear non-match: `distance_lo > close_relative_threshold`.
   - Under the default `1,000`-hash `k = 21` sketch with unvalidated default cut-offs (`0.0005` and `0.001`) and unvalidated default `z = 3.5`, a near-duplicate call needs `4` or fewer differing hashes (`0..=4`), no pair is called a close relative, and `5` to `62` differing hashes go to `UNRESOLVED_OVERLAP`.
   - When both sketches hold complete k-mer sets (`seen < sketch_size`), sampling variance is zero and `[distance_lo, distance_hi]` collapses to `[mash_distance, mash_distance]`.
   - Each query retains at most `MAX_HITS_PER_LAYER = 16` deterministic top hits per layer in `decisions.jsonl` (nearest by Mash distance for distance layers, smallest by `genome_id` for key layers) while recording exact pre-truncation hit counts across every layer under `ref_matches.total_hits`, and writes each finished query decision out to `decisions.jsonl` instead of holding all decisions in RAM.
   - `nearest_ref_id` and `nearest_ref_distance` in `decisions.jsonl` pick the hit with the smallest `mash_distance` across the first hit of `near_dup`, `close_relative`, and `cutoff_band`, breaking exact distance ties by `compare_genome_ids` (numeric `(taxon, suffix)` order before lexicographical order) so a closer `cutoff_band` hit is never hidden behind a more distant `close_relative` hit.
5. **Within-batch connected components (`D4_within_batch_dup`):**
   - Surviving queries are linked via Union-Find across normalized/alias-resolved assembly accessions, BioSample/SRA accessions, exact `assembly_sha256`, exact k-mer digest (`sha256_k31`, or `fnv64_k31` with `n_kmers` and `sketch_k31` agreement over the shared shorter prefix when both queries carry `sketch_k31`, refusing an empty `sketch_k31` with `n_kmers > 0` or paired with a non-empty sketch, with empty `sketch_k31` and `n_kmers > 0` already stopped at load), and within-batch `mash_distance_band` against `t_min = min(near_dup_a, near_dup_b)`: pairs with `distance_hi <= t_min` (or sketch distance `0.0 <= t_min`) link into one component, and pairs with `distance_lo > t_min` stay separate. For pairs inside the band (`distance_lo <= t_min < distance_hi`, reason `within_batch_near_dup_cutoff_error_band`): A query that stands alone in a band pair goes to `UNRESOLVED_OVERLAP`. A component's member that is not its representative goes to D4, band partner or none. The representative goes to `UNRESOLVED_OVERLAP` when its own sketch sits in the band with a query outside its component.
   - Each component elects the deterministic smallest `genome_id` under R0 `(taxon, suffix)` / lexicographical order as representative and excludes the remaining members (`components.json`).
6. **Longitudinal patient grouping (`subject_id`):**
   - Serial isolates sharing a normalized `subject_id` are grouped in `subject_groups.json` and share `split_group_id: "subject:<id>"` so downstream splits keep serial patient samples together without collapsing distinct serial isolates as `D4`.
   - A query sharing `subject_id` with a reference genome is flagged as `UNRESOLVED_OVERLAP` (`shared_subject_with_reference`).
7. **Unresolved overlap gating (`UNRESOLVED_OVERLAP`):**
   - Surviving representatives are excluded from `certified_clean` as `UNRESOLVED_OVERLAP` when they lack a non-empty `sketch_k21` (`missing_sequence_fingerprint`), match a reference only on same-species strain (`strain_only_reference_match`), sit inside the Wilson sketch error band of `near_dup_threshold` (`near_dup_cutoff_error_band`), `close_relative_threshold` (`close_relative_cutoff_error_band`), or a within-batch near-duplicate cut-off (`within_batch_near_dup_cutoff_error_band`), share a reference `subject_id`, fall in `CLOSE_RELATIVE` with missing query accessions (`missing_accessions_with_close_relative`) or against an unaccessioned reference (`close_relative_to_unaccessioned_reference`), or have missing accessions against a metadata-only reference index.
8. **Study-overlap tagging (`SHARED_BIOPROJECT`, `SHARED_PMID`):**
   - Tagged independently on each decision (after `--synonym-map` study alias resolution) without excluding distinct isolates or conflating study overlap with isolate identity.

### Measured cut-off error band on synthetic walks (`k = 21`, `s = 1000`, unvalidated default `z = 3.5`)

On synthetic substitution walks moving 1 distinct base substitution per step away from a reference copy under the unvalidated default cut-offs (`0.0005` and `0.001`) and unvalidated default `z = 3.5`, `mash_distance_band` gives exact Wilson score error-band edges of `5` to `36` differing hashes out of `1,000` (`d` in `[0.000119, 0.000881]`) around `0.0005` and `19` to `62` differing hashes out of `1,000` (`d` in `[0.000459, 0.001548]`) around `0.001` (`0` to `4` differing hashes call `D3_mash_near_dup`, `0` pairs call `CLOSE_RELATIVE`, `5` to `62` go to `UNRESOLVED_OVERLAP`, and `63` or more stay clean), producing `0` miscalls across all 4 walks:

| Synthetic walk | Steps | Exact | Near dup (`D3`) | `UNRESOLVED_OVERLAP` (`near_dup` band) | `UNRESOLVED_OVERLAP` (`close_rel` band) | Clean (no call) | True crossings | Miscalls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 40,000 bp, seed 1 | 80 | 0 | 1 to 5 | 6 to 41 | 42 to 70 | 71 to 80 | 20 and 40 | 0 |
| 40,000 bp, seed 2 | 80 | 0 | 1 to 2 | 3 to 45 | 46 to 63 | 64 to 80 | 20 and 40 | 0 |
| 40,000 bp, seed 3 | 80 | 0 | 1 to 9 | 10 to 38 | 39 to 63 | 64 to 80 | 20 and 40 | 0 |
| 500,000 bp, seed 4 | 800 | 0 | 1 to 21 | 22 to 412 | 413 to 761 | 762 to 800 | 250 and 500 | 0 |

Across 1,000 independent synthetic 40,000 bp pairs per cohort under the unvalidated default cut-offs (`0.0005`, `0.001`) and unvalidated default `z = 3.5`:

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
| `grm dedup screen`, clonal 10,000 refs x 5,000 queries (10,000 bp, 2 random substitutions per copy, hit cap `K = 16`) | 8 | 29.10 s | 418,800 KB (409.0 MiB) | 41.88 KB / ref record | exit 0 under `ulimit -v 8388608` (8 GiB); all 50,000,000 ref-query pairs inside search radius (`min = max = 10,000` hits/query), `<= 16` hits kept per layer, `decisions.jsonl` = 22,335,678 B, `D3 = 878`, `D4 = 48`, `UNRESOLVED_OVERLAP = 4,074`, `certified_clean = 0` |

In the clonal `10,000` references x `5,000` queries run above (all copies drawn from one synthetic `10,000 bp` genome with `2` random substitutions so every one of the `50,000,000` reference-query pairs sits inside the default search radius), keeping at most `MAX_HITS_PER_LAYER = 16` nearest hits per query per layer (while reporting exact pre-truncation counts in `ref_matches.total_hits`) and writing each finished query decision out to `decisions.jsonl` instead of holding all decisions in RAM kept peak RSS at `418,800 KB` (`409.0 MiB`) in `29.10 s` (exit code `0` under an `8 GiB` `ulimit -v` cap).

### Species-specific thresholds (`--thresholds`)

`--thresholds <json>` accepts a `grm-dedup-thresholds-v1` document mapping normalized species slugs (or two-word species names) to `(near_dup_threshold, close_relative_threshold)` pairs. The values `0.0005`, `0.001`, and `z = 3.5` are **unvalidated defaults**; sourcing validated species-specific cut-offs on real records requires a separate approved protocol fixed by a ruling first:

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
| `D3_mash_near_dup` | Remaining queries excluded at stage 4 as unambiguous genomic near-duplicates (`distance_hi <= near_dup_threshold`, or sketch distance `0.0 <= near_dup_threshold`). |
| `CLOSE_RELATIVE` | Non-exclusive count of queries with an unambiguous reference hit above the `near_dup_threshold` band and with `distance_hi <= close_relative_threshold`. |
| `D4_within_batch_dup` | Non-representative members of within-batch connected components excluded at stage 5. |
| `UNRESOLVED_OVERLAP` | Remaining queries excluded at stage 6 because sequence checks were absent, a strain-only reference match occurred, a sketch distance fell inside a cut-off error band (against a reference or within-batch), or close-relative/patient overlap could not be resolved. |
| `SHARED_BIOPROJECT` | Non-exclusive count of queries sharing a BioProject or study alias with a reference genome. |
| `SHARED_PMID` | Non-exclusive count of queries sharing a publication PMID with a reference genome. |
| `ACCESSION_GAP` | Non-exclusive count of queries lacking valid assembly, BioSample, and SRA accessions. |
| `certified_clean` | Queries surviving all exclusion stages (`claim_scope` lists only the checks that ran and the counts each covered). |

Marginal (non-exclusive) hit totals for every layer (including `CUTOFF_ERROR_BAND` and `STRAIN_ref_only`) are reported separately in `summary.json` under `layer_counts`, review/study tags within `certified_clean` alone are reported under `certified_clean_tags`, the per-layer hit cap is recorded under `max_hits_per_layer`, and synonym rows failing per-domain shape validation are counted under `synonym_rows_refused` alongside `synonym_pairs_loaded`. Per-query review tags are recorded under `review_tags` in `decisions.jsonl`.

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

- **Quoting disabled for TSV, strict RFC-4180 CSV parsing, non-CR/LF line handling, and exact row width checks:** TSV inputs are parsed with `csv.QUOTE_NONE` and verified against non-empty physical line counts so literal `"` characters (including fields starting with `"`) never swallow rows. TSV line counting, JSONL reading, and `--merge-synonyms` split lines only at CR (`\r`), LF (`\n`), and CRLF (`\r\n`), so raw U+0085 (`\x85`), U+2028, and U+2029 inside JSONL values or synonym fields (and all eight non-CR/LF separators `\x0b`, `\x0c`, `\x1c`, `\x1d`, `\x1e`, `\x85`, U+2028, and U+2029 inside TSV fields) read cleanly with exit code `0`. CSV inputs use `csv.reader(..., strict=True)`: an unclosed quote at EOF, invalid RFC-4180 quote syntax, a multiline row whose field count differs from `len(header)`, or a CSV field spanning lines with `len(header) - 1` (`n - 1`) or more delimiters stops the file with exit code `2`. A CSV field spanning lines with fewer than `len(header) - 1` delimiters (including a stray quote pair over short rows that joins two or more records into one row; one joined row can hold more than 2 records when stray quotes span multiple short rows before closing with fewer than `len(header) - 1` delimiters) reads as `1` row with exit code `0`. `rows_multiline` counts any parsed row with a top-level string value that holds CR (`\r`) or LF (`\n`), JSONL included (a value nested in a JSONL list or object is not counted), for each input file and totaled in the run summary alongside `rows_in`, `rows_out`, `rows_merged`, and `rows_refused`. Every single-line delimited row's field count is checked against the header length; any row with fewer or more fields than the header is refused, counted in `rows_refused` (`wrong_field_count`), and reported by row number and field counts only.
- **Per-file and total row accounting:** Every input file and the run summary report `rows_in`, `rows_out`, `rows_merged`, `rows_refused`, and `rows_multiline` (orthogonal to the partition), and fail with exit code `2` if `rows_in != rows_out + rows_merged + rows_refused`.
- **Conflicting rows refused:** Compatible repeated rows for one `genome_id` (such as multi-row AST exports, or rows differing only in sequencing runs or assemblies) merge and increment `rows_merged`. Rows for one `genome_id` naming different BioSamples or conflicting non-empty `species`, `strain`, `subject_id`, or `fasta_path` are all refused and counted in `rows_refused` so conflicting metadata is never silently dropped.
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
