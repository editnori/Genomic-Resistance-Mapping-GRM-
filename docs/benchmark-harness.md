# Unified published AMR tool benchmark harness

Not run yet. No published antimicrobial resistance (AMR) tool has been executed by this harness.

This page specifies Track A (`scripts/bench/`): a revision-14-safe, offline-capable benchmark harness for scoring calls produced by a caller-supplied runner against GRM's learners on identical isolates, splits, and scoring rules. Tool-specific executors wait for a run plan ruled on by the lead.

The harness produces deterministic, zero-ID result summaries (`grm-bench-result-v1`) and separates end-to-end delivered pipeline comparisons from fixed-learner representation comparisons. No external validation cohort may enter tuning or model selection, and no unsupported endpoint, `no_call`, `I` (intermediate), partial hit, missing-mark output, output differing from the caller-supplied mark, or runtime failure is mapped to Susceptible (`S`).

## Two-mode adapter protocol

Every tool under `scripts/bench/adapters/<tool>/` declares its mode and comparison scope in `manifest.json` (`grm-bench-adapter-v1`), its drug name mapping in `drug_map.tsv`, and its pre-committed species-drug support tiers in `species_support.tsv`. Database digests (`database_pin.sha256`) stay `null` in all committed manifests until a lead-ruled run plan fixes the real databases; zero manifests carry a made-up digest.

Active pipeline tools (10 tools; none executed yet):

| Tool | Mode | Comparison kind | Bootstrap cluster unit | Emits `I` | Execution status |
| --- | --- | --- | --- | --- | --- |
| `amrfinderplus` | `pretrained` | `end_to_end_pipeline` | `species` | No | Caller-supplied runner (not run yet) |
| `resfinder_pointfinder` | `pretrained` | `end_to_end_pipeline` | `species` | No | Caller-supplied runner (not run yet) |
| `card_rgi` | `pretrained` | `end_to_end_pipeline` | `species` | No | Caller-supplied runner (not run yet) |
| `staramr` | `pretrained` | `end_to_end_pipeline` | `species` | No | Caller-supplied runner (not run yet) |
| `kleborate` | `pretrained` | `end_to_end_pipeline` | `lineage` | No | Caller-supplied runner (not run yet) |
| `tbprofiler` | `pretrained` | `end_to_end_pipeline` | `lineage` | No | Caller-supplied runner (not run yet) |
| `mykrobe` | `pretrained` | `end_to_end_pipeline` | `lineage` | Yes (`r` mapped to `I`) | Caller-supplied runner (not run yet) |
| `xgboost` | `trainable` | `fixed_learner_representation` | `species` | No | Pinned library fitter via `outside.py` (not run yet) |
| `lightgbm` | `trainable` | `fixed_learner_representation` | `species` | No | Pinned library fitter via `outside.py` (not run yet) |
| `elasticnet` | `trainable` | `fixed_learner_representation` | `species` | No | Pinned library fitter via `outside.py` (not run yet) |

Registry-only adapter with no executor: `kover` has pre-committed adapter tables under `scripts/bench/adapters/kover/` (`executor_available: false`) and is excluded from the active runnable pipeline list (`ALL_TOOLS` and `run_lambda.py`). Any real `kover` executor waits for a lead-ruled run plan.

### Pretrained mode (`scripts/bench/pretrained.py`)

Pretrained callers deduplicate execution by `(species_slug, FASTA SHA-256)` content digest so identical FASTA files submitted under multiple distinct `genome_id`s execute the caller-supplied runner once and project the resulting calls to every matching `genome_id`. A single `genome_id` pointing to two distinct resolved file paths stops on conflict even when both files hold identical bytes; a symlink to the same file resolves to one run.

Each tool emits canonical `genome_calls.jsonl` records in local scratch storage outside the repository root:

```json
{"call":"R","genome_id":"<id>","reading":"who_assoc","species_slug":"mycobacterium_tuberculosis","tool_drug":"rifampicin"}
```

Required keys are `genome_id`, `species_slug`, `reading`, `tool_drug`, and `call` (`"R"`, `"S"`, `"I"`, `"no_call"`, `"failure"`, or `"unsupported"`). Optional keys are `score` (finite float in `[0, 1]`) and `reason` (mandatory non-empty string whenever `call` is `"no_call"`, `"failure"`, `"I"`, or `"unsupported"`).

Every one of the 7 pretrained output parsers (`amrfinderplus`, `resfinder_pointfinder`, `card_rgi`, `staramr`, `kleborate`, `tbprofiler`, `mykrobe`) requires an explicit caller-supplied finished-run mark (`FinishedRunMark` or dict, built by the caller or via `make_finished_run_mark`) carrying `run_completed=True`, integer exit code `0`, `output_byte_count`, and `output_sha256`. This draft takes no mark itself because it runs no tool; the parsers only check the mark the caller hands in. Without that mark, with a missing, `None`, non-integer, or nonzero `exit_code` (any non-integer `exit_code` such as `0.0`, `True`, `False`, or `"0"` returns a non-integer exit-code failure reason rather than `tool_nonzero_exit`), with `run_completed` not `True`, with a mark lacking a byte count or SHA-256 digest, or whenever the parsed bytes differ in length or SHA-256 from the caller-supplied mark, every expected drug maps to `"failure"` and not `"S"`. This digest check refuses missing or incomplete marks and output that differs from the mark the caller hands in (including row-boundary cuts or byte edits relative to that mark); any truncation already present before the caller took the mark is outside what comparing parsed bytes against that mark can catch. Empty output, missing trailing newline, mid-row or malformed JSON cuts, duplicate TSV header columns, non-finite JSON constants, missing required columns or schema fields, and explicit tool error markers map to `"failure"`. On all 5 JSON status fields (ResFinder top-level `status`, TB-Profiler top-level `status`, Mykrobe top-level `status`, ResFinder per-entry `status`, and TB-Profiler `qc.status` plus optional `target_qc[*].status`), a short named allow-list of success words (`ok`, `pass`, `passed`, `success`, `succeeded`, `complete`, `completed`, matched after `.strip().lower()`) governs acceptance and any other word (or a blank/non-string present value) maps to `"failure"` (on ResFinder entries, explicit non-binary call words for `unsupported`, `I`, and `no_call` map to those respective non-binary calls). On StarAMR summary TSVs, the single row's `Isolate ID` must equal the exact `genome_id` (blank `Isolate ID` maps to `"failure"` with `staramr_empty_isolate_id`, and any mismatch maps to `"failure"` with `staramr_isolate_id_mismatch`), and the `Quality Module` column accepts `passed` (matched after `.strip().lower()`) as its one success word; `failed` maps non-resistant expected drugs to `"no_call"`, while a blank cell or any other value maps to `"failure"`. On Kleborate TSVs, the single row's `strain` must equal the exact `genome_id` (blank `strain` maps to `"failure"` with `kleborate_empty_strain_id`, and any mismatch maps to `"failure"` with `kleborate_strain_id_mismatch`). On Mykrobe JSON output, the top-level object must carry a JSON object keyed by the exact `genome_id` and missing or non-object `genome_id` maps to `"failure"` (`mykrobe_missing_sample_entry`, with no lone-entry fallback); the run plan requires each Mykrobe run to name its sample by the exact `genome_id` so the output JSON keys that isolate's entry under `genome_id`, and likewise requires each StarAMR and Kleborate run to name its input by the exact `genome_id` so StarAMR's `Isolate ID` and Kleborate's `strain` match `genome_id` exactly. An absent top-level `status` key (and an absent ResFinder per-entry `status` key) keeps today's reading, whereas for TB-Profiler a missing or blank `qc.status` or a missing/empty `target_qc` block always maps to `"failure"`, and any drug lacking a `target_qc` coverage row or having `< 100%` target depth coverage maps to `"no_call"` unless a resistant call stands. Partial hits (such as contig-end partial hits, partial hits excluded by an intact reading, or `< 100%` target depth coverage) and missing per-drug entries map to `"no_call"`. Unsupported species or drug pairs map to `"unsupported"`. Intermediate markers map to `"I"`. Under Kleborate's `acquired_only` reading, mutation columns map to `"no_call"` rather than forcing `"S"`.

When projecting multi-drug proxy mappings (such as TBProfiler `levofloxacin,moxifloxacin` mapped to `ciprofloxacin`), calls combine deterministically by precedence `R > failure > no_call > unsupported > I > S`, so a detected resistance determinant stands over incomplete coverage while failures, no-calls, unsupported calls, and `I` never collapse to `"S"`. When projecting comparator learner scores, any score that is `None`, non-numeric, `NaN`, infinite, `< 0.0`, or `> 1.0` is refused with `ValueError` and never mapped to `"S"`; a score equal to the cutoff (`0.5`) calls `"R"`.

Genome-level calls project onto three split types:

1. GRM revision 14 drawn splits (`random`, `lineage`) from `grm export` `dataset.json` (which must declare `selection_role` and `evaluation_revision: 14`) or revision 14 compact reports.
2. Supplied fold files (`grm-fold-file-v1`, matching `src/learn/foldfile.rs`) for `study-whole`, `time`, and other reviewed partitions, scoring only `test` folds and recording the raw-byte SHA-256 of the fold file.
3. External deduplicated cohorts (`grm-external-cohort-v1`), which must declare `deduplicated: true` and `selection_role: "evaluation_only"`. Any attempt to perform tuning, threshold selection, or tool/model selection on an `evaluation_only` cohort is refused.

Both `project_onto_rev14_dataset` and `project_onto_fold_file` stop on any `grm export` document whose `evaluation_revision` is not the integer `14` (without echoing the document's value). A compact report that states `evaluation_revision` must state the integer `14` too, and one with no revision field projects without one. All three projections also stop when records of the projected reading repeat a `(species_slug, genome_id, tool_drug)` key (including genome failure records), reporting only the duplicate count, as the file reader and writer also stop on repeated keys.

### Trainable mode (`scripts/bench/trainable.py`)

Trainable tools run per `(dataset, split, outer_fold)` consuming `grm export` (`dataset.json` + `matrix.bin`) or a `grm-fold-file-v1` partition:

- **Mandatory export role.** `run_trainable_dataset` reads `selection_role` directly from the export's `dataset.json` and stops if it is missing, unknown, conflicts with a caller argument, or equals `"evaluation_only"`.
- **Fold parity.** Drawn splits verify exact outer-fold parity against GRM's own reports via `scripts/c7-outside/plans.py`: fold counts by class (`export_shape` vs. `result_shape`), outer-fold membership by sorted genome-ID SHA-256 (`export_members` vs. `report_members`), and seed-42 `input_fingerprint`.
- **Training-only preprocessing and inner-fold screening.** Every learned step (candidate support floor, chi-square feature screening, feature standardization, inner cross-validation, and boosting early-stopping holdouts) executes strictly on training folds. For `elasticnet`, chi-square feature screening runs strictly inside each inner CV fold on that inner fold's training split (`train & (inner != j)`), while the penalty grid stays on the outer training fold. Outer test labels are withheld from the `FoldFitContext` passed to every fitter.
- **Per-fold accounting.** Each outer fold emits `{fold, n, n_train, n_train_resistant, n_candidates, n_screened, tp, fp, tn, fn, no_call_r, no_call_s, i_r, i_s, failure_r, failure_s}` plus optional `loss_sum` (clipped to `[1e-4, 1 - 1e-4]` as in `src/cutoff.rs`).
- **Local-only out-of-fold vectors.** Optional out-of-fold score vectors for selective-calling interop (`grm-bench-oof-scratch-v1`) may be written only to an explicit scratch directory verified by `Path.resolve()` to sit outside the repository root and strictly separate from the result output directory.

### Canonical drug vocabulary and `I` handling

`scripts/bench/vocab.py` parses `GRM_VOCABULARY`, `INHIBITORS`, `OVERRIDES`, and `single_class` directly from `src/drugs.rs`. Every `canonical_drug` in every adapter's `drug_map.tsv` and `species_support.tsv` must satisfy `src/drugs.rs` canonicalization (lowercase principal ingredients sorted alphabetically, beta-lactamase inhibitors sorted alphabetically last, joined by `/`).

Every adapter manifest declares:

- `i_handling`: whether the tool emits intermediate calls and its policy (`"separate_count_never_map_to_s"`). Tools such as Mykrobe that emit minor-allele or intermediate tokens (`"r"`) map them to canonical `"I"`, counted separately in `i_r` and `i_s`, and never mapped to `"S"`.
- `genotype_to_drug_rule`: the deterministic rule translating tool output into `"R"`, `"S"`, `"I"`, `"no_call"`, `"failure"`, or `"unsupported"`.
- `comparison_kind`: `"end_to_end_pipeline"` for delivered FASTA-to-call pipelines (`amrfinderplus`, `resfinder_pointfinder`, `card_rgi`, `staramr`, `kleborate`, `tbprofiler`, `mykrobe`) vs. `"fixed_learner_representation"` for external learners fit on GRM's exported feature representation (`xgboost`, `lightgbm`, `elasticnet`).

## Four-tier pre-committed support registry

Before running a tool, every `(species_slug, canonical_drug)` endpoint in the 274 revision-14 GRM datasets is assigned one of four tiers in `scripts/bench/adapters/<tool>/species_support.tsv`:

| Tier | Pooling rule | Denominator rule |
| --- | --- | --- |
| `supported_primary` | Eligible for `summary_primary` when common-support counts reach at least 25 R and 25 S | Counted in both primary and full-cohort denominators |
| `supported_ungraded` | Reported in `summary_ungraded`; never pooled into `summary_primary` | Counted in full-cohort denominator (e.g., TBProfiler cycloserine and para-aminosalicylic acid with zero WHO v2 graded entries) |
| `proxy_class` | Reported in `summary_proxy_class`; never pooled into `summary_primary` | Counted in full-cohort denominator (class-level or related-drug projections) |
| `unsupported` | Excluded from performance medians; never mapped to `S` | Counted in `full_denominator_coverage` with an explicit `unsupported_reason` |

Any `(species_slug, canonical_drug)` pair absent from `species_support.tsv` (such as an unmapped external-cohort endpoint) defaults to `unsupported` (`not_in_precommitted_support_registry`) and is never mapped to `"S"`.

## M datasets dual-reading rule

Under the label rule fixed in `docs/assumption-plan-corrections.md` (`Label rule` and `M run`), 36 of the 274 revision-14 datasets are marked `M` (holding a genome-antibiotic pair with `S`+`I` or `I`+`R` lab records under `r-or-s-wins`):

- 35 lie in lineage set `L` and are marked `in_M = 1` in `scripts/c3-inputs/lists.tsv` (268 datasets).
- The 36th held `M` dataset is `staphylococcus_aureus__vancomycin`, which has no lineage split so lies outside `L`. Its source in the committed repository is the complement of the 238 non-`M` datasets in `reference/refit-result/page-c8-datasets.tsv` (gated by `reference/refit-result/gates.txt` against the label count's `datasets.tsv`: "the 238 datasets are exactly those of the label count's datasets.tsv that are not M") within the 274 revision-14 datasets in `reference/tie-rule/datasets.tsv`.

`scripts/bench/protocol.py::load_rev14_m_registry` loads all 36 held `M` datasets from those committed tables and cross-checks exact agreement on all 268 rows of `scripts/c3-inputs/lists.tsv`. All three pretrained projections (`project_onto_rev14_dataset`, `project_onto_fold_file`, `project_onto_external_cohort`), `score_pretrained_cohort`, `score_trainable_cohort`, and `run_trainable_dataset` enforce `resolve_dataset_in_m` against this committed 274-dataset registry: whenever a caller leaves `in_m` unset (`None`) on any of the 274 committed datasets, it resolves to the committed table's mark (`True` for the 36 held `M` datasets and `False` for the 238 non-held datasets); for any of the 274 committed datasets, a stated `in_m` mark that differs from the committed table stops the run with `ValueError` (both `in_m=False` on any of the 36 held `M` datasets and `in_m=True` on any of the 238 non-held datasets), while a matching stated `in_m` mark passes. Any dataset name not equal to a committed name that matches one of the 36 held `M` datasets after trimming spaces, lowercasing, and folding runs of underscores (`re.sub(r"_+", "_", name.strip().lower())`) stops the run with `ValueError` even when `in_m=False` or `in_m=True` is explicitly provided, so near-miss names must match the committed held `M` name exactly. For other datasets outside the 274 committed datasets, a stated boolean `in_m` mark (`in_m=True` or `in_m=False`) still serves the dataset, while leaving `in_m` unset (`None`) or passing a non-boolean stops the run. On any held `M` dataset, all three pretrained projections and `run_trainable_dataset` stop when `i_record_genome_ids` is absent (`None`) or names any genome ID outside the cohort; an empty list (`[]`) or set (`set()`) passes.

Every endpoint marked `in_m: true` reports both readings side by side in `endpoints[*].m_readings` with zero refitting:

1. `all_scored`: scored on all eligible genomes under `r-or-s-wins`.
2. `without_i_records`: scored from the identical predictions/calls after dropping genomes whose lab records for that antibiotic hold an intermediate (`I`) call, with no model refit, applying the same 25-per-class eligibility floor and recording `dropped_r`, `dropped_s`, `dropped_n`, and `small_list_flag` (true when either dropped class holds 1 to 4 genomes per `docs/assumption-plan-corrections.md`, `Small lists`).

Unmarked datasets (`in_m: false`) emit one reading (`all_scored`). A claim on a marked `M` dataset stands only if it holds in both readings.

## Time-split provenance rule

Time-split evaluations must carry a validated `time_provenance` block enforced by `protocol.validate_time_provenance`. Time splits inside BV-BRC are never labeled prospective; any label containing `"prospective"` is refused. Release dates (`software_release_date`, `database_release_date`, `weights_release_date`) are taken strictly from the adapter manifest pins and never from operator CLI flags or caller overrides. Every date is parsed as a real calendar date via `datetime.date.fromisoformat`.

- **`pins_before_cutoff`** is accepted only when `fold_cutoff_date`, `software_release_date`, `database_release_date`, `weights_release_date`, and `training_labels_max_date` are all present, valid calendar dates, and dated on or before `fold_cutoff_date` (for both pretrained and trainable modes). Missing any one stops the run.
- **`retrospective_modern_db`** is mandatory whenever a pretrained tool with a modern, post-cutoff, or undated database/software release (or weights dated after the cutoff) is run on a BV-BRC insertion-date time split (`is_bvbrc_insertion_time_split: true`). Any BV-BRC insertion-date time split stops without a valid `fold_cutoff_date` in both pretrained and trainable modes before any label check.
- **`retrospective_same_db`** and **`external_retrospective`** label retrospective splits within BV-BRC or across external cohorts.

## Unified scoring core (`grm-bench-result-v1`)

`scripts/bench/score.py` aggregates projected calls or trainable fold counts into a deterministic `grm-bench-result-v1` JSON document using only Python's standard library and NumPy. Both cohort scorers require an adapter of the matching mode (`pretrained` or `trainable`), check every input's `split_scheme` first (refusing any mismatch or missing trainable scheme, naming a scheme only when it is a string with no listed ID and withholding any scheme that holds a listed ID or is not a string behind a fixed word), and check right after that every input's tool matches `adapter.tool` (in `score_pretrained_cohort`, every endpoint's `tool` must be the exact `str` equal to `adapter.tool`; in `score_trainable_cohort`, every run's `"tool"` must be a string equal to `adapter.tool`), reporting only the failing count and `adapter.tool` and never echoing an input's own tool value.

The scoring core enforces these rules:

- **Pairwise common-support and full-denominator coverage.** For each comparator learner, tool and learner are restricted to the identical set of isolates where both emit a binary `"R"` or `"S"` call, requiring `called_r >= 25` and `called_s >= 25` for eligibility (`eligible_common_support`). Paired discordance (`tool_only_right`, `learner_only_right`, `both_right`, `both_wrong`, `calls_agree`) and exact two-sided McNemar `mcnemar_p` are reported alongside `full_denominator_coverage` across all four support tiers.
- **Exact Clopper-Pearson and McNemar tested caps and measured errors (`scripts/bench/measure_stat_caps.py`).**
  - `clopper_pearson_ci(k, n)`: regularized incomplete beta continued fraction + 64-step bisection, capped at `n <= 10,000,000` (`CLOPPER_PEARSON_MAX_N`). Against a 60-digit `decimal` reference at `n = 10,000,000`, the largest observed absolute error across `1,095` measured `k` values (the `95`-point deterministic grid plus `1,000` additional seeded random `k` values across `0 .. 10,000,000`, seed `20261204`) in `scripts/bench/measure_stat_caps.py` is `2.875e-12` (`2.874604306434e-12` at `k = 4,472,495`, `lo` bound; `lo <= k / n <= hi` and zero bound inversions; on the `95`-point grid alone the largest observed error is `1.841e-12` at `k = 1,000,000`, `hi` bound). This figure is the largest error on those `1,095` measured `k` values and is not a bound over every `k`. Counts above `10,000,000` raise a single-line `ValueError`.
  - `mcnemar_exact_p(b, c)`: exact integer `math.comb` for `m = b + c <= 1,000` and O(1)-memory log-space ratio sum for `1,000 < m <= 100,000` (`MCNEMAR_MAX_DISCORDANT`). Measured max absolute error over all `50,001` values of `k` in `0 .. 50,000` at `m = 100,000` against an exact big-integer binomial sum in `scripts/bench/measure_stat_caps.py` is `2.441e-10` (at `k = 49,980`; zero list allocation). Counts above `100,000` raise a single-line `ValueError`.
  - Wilson score 95% CIs are reported alongside Clopper-Pearson CIs for every rate.
- **No-call and failure sensitivity bounds.** Every endpoint reports worst-case and best-case bounds for sensitivity, specificity, VME, ME, and balanced accuracy under `no_call + failure` (`bounds_no_call_failure`) and under all uncalled categories (`bounds_all_uncalled`).
- **Clustered bootstraps (4,000 draws, deterministic SHA-256 seed) and empirical synthetic coverage (`scripts/bench/measure_bootstrap_coverage.py`).**
  - Multi-species tools (`bootstrap_cluster_unit: "species"`) resample sorted species with replacement (4,000 draws, 95% interval at the 101st and 3,900th sorted draws via `BOOTSTRAP_LO_INDEX = 100` and `BOOTSTRAP_HI_INDEX = 3899`). Based on the 200-case synthetic coverage measurement below, `coarse_cluster_warning: true` triggers whenever fewer than 20 species enter the set (`MIN_SPECIES_UNWARNED = 20`).
  - Single-species and species-complex tools (`tbprofiler`, `mykrobe`, `kleborate`; `bootstrap_cluster_unit: "lineage"`) join lineage clusters across endpoints by union-find ordered by smallest genome ID and draw 4,000 lineage-cluster resamples. Every interval records `valid_draw_count`, `total_draws`, and `min_valid_draws`, and omits the interval (`null`) whenever `valid_draw_count` falls below the 95% floor (`3,800` of `4,000` draws). For each comparator, the lineage-cluster bootstrap runs over that comparator's pairwise-eligible endpoints alone, and comparator interval keys are left out when no endpoint is eligible or the eligible endpoints form only 1 lineage group.

Measured empirical 95% CI coverage on 200 synthetic cases per setting, reproduced by `python3 -I -B scripts/bench/measure_bootstrap_coverage.py --format markdown` (species seed `20261203`: species means `N(0.80, 0.08^2)`, 3 endpoints/species with `N(0, 0.02^2)` noise; lineage seed `20261204`: 40 clusters x 10 genomes with cluster rates `Uniform(0.65, 0.95)` for R and `Uniform(0.75, 0.95)` for S):

| Bootstrap setting | Synthetic cases | Measured 95% CI coverage | `coarse_cluster_warning` |
| --- | --- | --- | --- |
| Species, 6 clusters | 200 | mean 177/200 (88.5%), median 186/200 (93.0%) | `true` |
| Species, 8 clusters | 200 | mean 181/200 (90.5%), median 188/200 (94.0%) | `true` |
| Species, 10 clusters | 200 | mean 183/200 (91.5%), median 192/200 (96.0%) | `true` |
| Species, 12 clusters | 200 | mean 184/200 (92.0%), median 188/200 (94.0%) | `true` |
| Species, 15 clusters | 200 | mean 182/200 (91.0%), median 188/200 (94.0%) | `true` |
| Species, 20 clusters | 200 | mean 190/200 (95.0%), median 188/200 (94.0%) | `false` |
| Lineage, 40 clusters | 200 | BA 189/200 (94.5%), sens 191/200 (95.5%), spec 189/200 (94.5%) | N/A |

- **Zero-ID hygiene, ID-holding files, and repository-path refusal.** `grm-bench-result-v1` contains no genome IDs, no per-genome predictions, no raw features or sequences, no wall clock, and no peak RSS. `check_zero_id_hygiene` enforces a strict top-level key allow-list, a recursive forbidden-key check, accession/sequence regex scans, and literal-token scanning across the six tested ID shapes (letters with hyphens, letters with underscores, pure numeric, dot-separated numeric, plain alphanumeric, and punctuation-bearing tokens) across all seven tested delimited contexts (standalone, trailing dot, file extension, numeric ending, between two dots, hyphenated, and underscored, alongside `scripts/c7-outside/scan.py`), in each of its decoded keys and string values alone and in each number as the JSON text writes it, so an ID that JSON escaping respells (a quote, a backslash, a control character or a non-ASCII character) is still found and no match runs across JSON punctuation. The pretrained scorer scans its own result against the caller's known genome IDs together with every genome ID its projected endpoints carry, their I-record IDs included, so a dataset name that holds one stops the scorer even when the caller lists none. Every scratch or run file that can hold genome IDs or unit IDs (including the `.tmp` twin a crash between write and `os.replace` rename can leave beside each atomically written ID-bearing file) is listed below:
  1. `genome_calls.jsonl` and its crash-window atomic twin `genome_calls.jsonl.tmp` (written by `scripts/bench/pretrained.py`),
  2. out-of-fold scratch files `*.oof.json` and their crash-window atomic twins `*.oof.json.tmp` (written by `scripts/bench/trainable.py`),
  3. run-level `DONE` listing and its crash-window atomic twin `DONE.tmp` (lists relative paths and SHA-256 digests of verified result files returned by units or callers inside the output directory; files under `results/` that no unit returned are listed in `DONE` as found, with no record to check them against; `LambdaRunner` refuses any result path containing a known genome ID before writing `DONE` and scrubs known genome IDs from both the `FAILED` file text and the raised exception message),
  4. checkpoint sentinel filenames `checkpoints/<unit_id>.DONE`, `checkpoints/<unit_id>.FAILED`, and their crash-window atomic twins `checkpoints/<unit_id>.DONE.tmp`, `checkpoints/<unit_id>.FAILED.tmp`, plus run-level `FAILED` and `FAILED.tmp` (written by `_write_atomic` in `scripts/bench/run_lambda.py`),
  5. unit checkpoint mark text inside `checkpoints/<unit_id>.DONE` (`unit=<unit_id>` and `result_file_hashes`, mapping relative result paths to their SHA-256 digests) and `checkpoints/<unit_id>.FAILED` (`unit=<unit_id>`, scrubbed against `known_genome_ids`), plus their `.tmp` twins during an interrupted write before rename,
  6. `logs/timing.tsv` (written by `scripts/bench/run_lambda.py`), and
  7. side logs under `logs/` written by a caller or tool inside the run directory.
  All harness writers resolve their target path with `Path.resolve()` and refuse any path inside the repository root.

## Lambda execution runner (`scripts/bench/run_lambda.py`)

`scripts/bench/run_lambda.py` provides the execution harness for Lambda hosts:

- **Pinned `run-manifest.json` with unit payload hashes.** Records tool version, database pin, deterministic SHA-256 of the local database directory/file, SHA-256 of `manifest.json`, `drug_map.tsv`, and `species_support.tsv`, SHA-256 of every `(unit_id, payload_sha256)` entry (`units_sha256` and `unit_entry_sha256s`, keeping `run-manifest.json` zero-ID), Python/NumPy versions, optional environment lock SHA-256, `offline` flag, `split_scheme`, validated `selection_role` (refusing unknown roles and refusing `evaluation_only` on trainable preflights/runs), and validated `time_provenance` (taking release dates strictly from manifest pins). A `Path` in a unit payload joins its hash with the SHA-256 of its file or directory contents (stopping without echoing the path if the path is missing, an empty directory, or unreadable), so a changed input stops a resume. Any other path-like value, such as a `PurePosixPath` or an object with `__fspath__`, hashes its contents the same way, with the digest a `Path` to the same file gives; a `str` or `bytes` value is hashed as a value. Links inside an input directory are followed, so a file changed behind a directory link stops a resume too. The walk follows at most 100 links (`LINK_CHAIN_CAP`) to resolve 1 link, and a longer chain stops the run. The walk's stops and the database and asset pin stops name the pin or payload and print no part of its path. 2 limits fail closed: a fan of directory links is walked once down every path through it, so a deep fan takes time, and a tree whose real path passes 4,095 bytes behind a link stops.
- **Mandatory DB/asset SHA-256 pin and `--known-ids`.** Every pretrained run or preflight requires `--db-path` and a pinned database SHA-256 (from `database_pin.sha256` once a run plan sets it, or `--expected-db-sha256`), and any trainable run given an asset `--db-path` likewise requires a valid pinned SHA-256; missing or mismatched digests stop the run. The CLI stops unless `--known-ids` supplies a non-empty list of known genome IDs.
- **Offline mode (`--offline`).** Strips proxy environment variables and exports offline environment flags (`GRM_BENCH_OFFLINE=1`, `HF_HUB_OFFLINE=1`, `CONDA_OFFLINE=1`, `PIP_NO_INDEX=1`, `NO_NETWORK=1`).
- **Atomic checkpointing, `DONE` removal, and zero-ID hygiene scan.** Starting a run or refusing a resume removes any existing `DONE` sentinel immediately so a stale `DONE` never survives a failed rerun or sits beside `FAILED`, or the run stops. When a unit finishes, the runner refuses any returned result path that is missing, non-regular, a symlink, or outside the output directory (checking both lexical and resolved containment), hashes every returned result file with SHA-256, and writes an atomic `checkpoints/<unit_id>.DONE` sentinel recording `manifest_sha256`, `payload_sha256`, and `result_file_hashes`; failures write `checkpoints/<unit_id>.FAILED` and run-level `FAILED` with known genome IDs scrubbed across all tested token shapes and delimited contexts. Resuming an existing output directory refuses any configuration, pin, or payload change in `run-manifest.json`, and skips a completed unit only when its checkpoint mark matches the manifest hash and unit payload hash, carries valid result file SHA-256 hashes, and every recorded result path stays contained inside the output directory without symlinks, exists as a regular file, and matches its recorded SHA-256 on disk; whenever a result file is missing or changed, the mark carries no result hash, or a recorded path escapes the output directory, the runner removes the stale mark and reruns the unit. Wall seconds, CPU seconds, and peak RSS are written exclusively to `logs/timing.tsv`. Before writing the run-level `DONE` file, the runner verifies every expected result file exists inside the output directory and matches its recorded SHA-256 (never silently dropping missing paths), and confirms `run-manifest.json` and every file under `results/` (both file contents and relative paths) pass the zero-ID hygiene gate.
- **Scrubbed error handling and CLI exit codes.** Every `except` handler across `run_lambda.py` keeps only the caught exception (with zero calls and zero raises inside handlers) and runs all formatting, scrubbing, and `FAILED` writes after the `try/except` block closes. All 14 `_run_impl()` failure writes (the 12 `_write_failed` sites routed through `_write_failed_in_run_impl`, plus the unit-failure timing row and unit `.FAILED` mark writes) and `run()`'s `_write_failed_after_handler` keep the first outcome when `SystemExit(0)` or `SystemExit(None)` fires during a failure write; when a non-zero `SystemExit`, `KeyboardInterrupt`, `GeneratorExit`, `asyncio.CancelledError`, or another `BaseException` stop fires during an inner `_run_impl()` failure write, it re-raises after the `try/except` block closes so `LambdaRunner.run()` scrubs it, records `FAILED` (`run_stopped` for `asyncio.CancelledError` or other non-exit stops, `run_interrupted` for `KeyboardInterrupt`, `SystemExit`, or `GeneratorExit`), and raises a fresh scrubbed exception. Best-effort `FAILED` writes in `run()` (`_write_failed_after_handler`), `unit_validate` (invalid or duplicate `unit_id`), and `output_dir_mkdir` skip `Exception` write errors, while the 9 post-directory `_run_impl()` `FAILED` writes and both unit-failure sidecar writes propagate `Exception` write errors to `run()` as fresh scrubbed `BenchError` exceptions. `main()` catches any `BaseException` stop during its printed stderr line with no traceback, returning `130` on `KeyboardInterrupt` and the run's exit code otherwise. Exception classification and formatting use `issubclass(type(exc), ...)` rather than `isinstance(exc, ...)` so a hostile `__class__` property never runs or leaks, convert strings to plain `str`, guard `code`, `int(code)`, `strerror`, and `reason` reads (including in `load_known_ids_file`, `_verify_resume_mark`, and `_run_impl()`), catch any `BaseException` from `str()` other than `KeyboardInterrupt`, replace any type name holding a listed ID as a substring with `error` or `stop`, and fall back to the safe type name on any non-`KeyboardInterrupt` `BaseException` in the formatter's first pass while preserving `SystemExit` integer codes (`0`..`255` in `main()`, clamping out-of-range integers to `1`, and `0` on `None`) so a second stop during formatting or a `FAILED` write carries no listed ID in its context or traceback. `LambdaRunner.run()` raises a fresh exception with empty `__cause__` and `__context__`: `BenchError` for runner, I/O, or runtime failures (using safe type and guarded `strerror` alone for `OSError`), a fresh exception of the same type with scrubbed text (preserving integer codes on `SystemExit`) for `KeyboardInterrupt`, `SystemExit`, and `GeneratorExit`, and for any other `BaseException` stop (such as `asyncio.CancelledError` or a custom stop class), writing `FAILED` (`step=run_stopped`) after the block and raising a fresh scrubbed `BenchError` naming the safe stop type so `main()` exits `1`. Dry-run JSON output prints `done_path` (`DONE`) and `timing_path` (`logs/timing.tsv`) relative to `--out`. CLI `main()` catches `BenchError`, `OSError`, other `Exception`, `KeyboardInterrupt`, `SystemExit`, `GeneratorExit`, and any other `BaseException` stop, printing one scrubbed `run_lambda.py: refused: ...` line to stderr with no traceback. One known limit remains: message text scrubbing still misses a listed ID glued directly to letters (a separate follow-up draft closes that limit):

| Exit code | Condition |
| --- | --- |
| `0` | Dry-run preflight succeeded (printing `done_path` and `timing_path` relative to `--out`), `--help`, or `SystemExit(0)` / `SystemExit(None)` (1 scrubbed stderr line with no traceback on `SystemExit`) |
| `1` | `BenchError`, `OSError`, other `Exception`, `GeneratorExit`, other `BaseException` stops (such as `asyncio.CancelledError`), non-integer `SystemExit`, or integer `SystemExit` outside `0` to `255` (1 scrubbed `run_lambda.py: refused: ...` line with no traceback) |
| `2` | Invalid command-line arguments (1 fixed stderr line repeating no argument) or missing `--dry-run` |
| `130` | `KeyboardInterrupt` (1 scrubbed `run_lambda.py: refused: ...` line with no traceback) |
| `0`..`255` | Integer `SystemExit(code)` keeps an integer code from `0` to `255` and any other exits `1` (1 scrubbed `run_lambda.py: refused: ...` line with no traceback) |

## Verification

Run the synthetic unit suite in Python 3.12 with NumPy 1.26.4 (no external ML or bioinformatics libraries required):

```sh
for seed in 0 1 4242; do
  env -i PATH=/usr/bin:/bin HOME="$HOME" PYTHONHASHSEED="$seed" \
    python3 -s -P -B -W error -m unittest discover -s tests/bench -t . -v
done
python3 -I -B -W error -m unittest discover -s tests/bench -t . -v
```

Preflight a Lambda manifest from the repository root in offline dry-run mode (trainable adapter; pretrained adapters additionally require `--db-path <local-db>` and `--expected-db-sha256 <sha256>` until a lead-ruled run plan pins `database_pin.sha256`):

```sh
PREFLIGHT_TMP="$(mktemp -d)"
printf 'syn_iso_0001\nsyn_iso_0002\n' > "$PREFLIGHT_TMP/known_ids.txt"
python3 -s -B -m scripts.bench.run_lambda \
  --tool xgboost \
  --out "$PREFLIGHT_TMP/out" \
  --split-scheme lineage \
  --time-provenance retrospective_same_db \
  --known-ids "$PREFLIGHT_TMP/known_ids.txt" \
  --offline \
  --dry-run
rm -rf "$PREFLIGHT_TMP"
```
