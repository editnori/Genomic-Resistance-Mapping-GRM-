# Nested selective calling and abstention

An experiment, off by default, for evaluating whether calibrated abstention reduces false-susceptible calls (very major errors, VME) under lineage and study shifts, and whether nearest-training genomic distance adds value beyond classifier score margin alone.

`grm learn --exp-selective <DIR>` turns the experiment on for that run. Without the flag, `grm learn` standard reports and fold-file outputs are unchanged byte for byte once wall-clock `seconds` is removed, `EVALUATION_REVISION` remains 14, `REPORT_SCHEMA` remains 2, `LearnerResult.conformal` remains empty, and no fit changes. With the flag on, standard reports and fold-file outputs still match a flag-off run (once `seconds` is removed), and the emitted `*.selective.json` files omit wall-clock timers so they are byte-for-byte SHA-256 identical across repeated runs and thread counts.

Every split here (`random`, `lineage`, `study-whole`, `time`) is a retrospective split inside one database, for research use. A run of `--exp-selective` on the release is a separate plan, fixed by a lead ruling before its count.

## Design principles

1. **Zero outer-test leakage.** Every calibration threshold `(tau_blind, t_lo, t_hi, tau_margin, tau_distance, tau_joint)`, every class-conditional Mondrian conformal quantile `(q_r, q_s)`, and every parameter of the joint margin+distance risk model is fit strictly inside outer training fold `T_f`. Outer test labels `y[E_f]`, outer test features `X[E_f]`, and outer test distances `D[E_f, *]` are never read during calibration.
2. **Fold-safe Mash distances.** Pairwise Mash distances are computed over active cohort genomes from cached MinHash sketches (`species/<slug>/sketches.bin` if present, otherwise read-only cached `species-check/sketches/<genome_id>.json` at `k = 21, s = 1000`) via `cluster::distance_matrix`, never from `structure.json`'s species-wide `nearest` (which leaks across outer test folds):
   - Calibration sample `i in T_f`: `d_inner(i) = min_{j in T_f, inner_fold[j] != inner_fold[i]} D[i, j]`, strictly excluding outer test fold `E_f` and `i`'s own inner fold (keeping entire lineage groups whole on `lineage` splits and entire outer study folds whole on `study-whole` splits).
   - Outer test sample `u in E_f`: `d_outer(u) = min_{j in T_f} D[u, j]`, strictly against outer training references `T_f` only.
   - When sketches are absent, score-only policies (`outcome_blind`, `score_margin`, and Mondrian conformal) still run while distance-dependent policies (`mash_distance`, `margin_plus_distance`) are explicitly marked unavailable with a zero-ID reason.
3. **Nested out-of-inner-fold score collection.** Inside each outer training fold `T_f`, a nested inner-fold collector (`collect_inner_oof` in `src/learn/selective.rs`, reusing `inner_pick::inner_partition` and `inner_pick::inner_seed`) draws `k` group-separated inner folds (lineages for `lineage`; outer study folds for `study-whole` / `study-*`, stepping down to 2 inner folds or lineages only if fewer than `k` valid study-fold groups exist in `T_f`; k-mer-identical copy groups via `tuning_groups` for `random` and `time`), keeps inner learner hyperparameter tuning grouped by `tuning_groups(scheme, groups, duplicates)`, fits each of the five release learners (`scm`, `cart`, `rf`, `gbt`, `lasso`) strictly on `T_f \ inner_j`, and returns raw out-of-inner-fold scores `s_inner[l][i]` and null-fit flags for every `i in T_f`. Top-level `inner_folds` records the requested target, while each outer fold's `calibrations[f]` entry records `inner_folds_run` (the actual inner fold count executed on outer fold `f`) and `inner_grouping` (`"study"`, `"lineage"`, `"duplicate_group"`, or `"random"`).
4. **Stale-output invalidation.** Every `*.selective.json` file records `run_settings` (evaluation configuration, `min_support`, `seed`, and release learners), `companion_report_sha256` (canonical SHA-256 of the companion report or fold-file result after recursively stripping `"seconds"`), and `sketch_inputs_sha256` (canonical SHA-256 of the cohort sketch inputs read for active genomes, covering each active genome's sketch with its source and any active genomes lacking a sketch). When resuming against current reports with `--exp-selective`, `run_settings`, `companion_report_sha256`, and `sketch_inputs_sha256` are compared against the current run and sketch inputs, and missing, unreadable, unparsable, older-format, or mismatched `*.selective.json` files are automatically rewritten. Runs without `--exp-selective` leave the selective output directory untouched, so after a data, settings, or sketch change an older `*.selective.json` file can remain beside a newer standard report until the next `--exp-selective` run, and a dataset that falls below its class minimum in a run without the flag keeps its selective files, with no report beside them, until the next flagged run (and `summarize.py` does not inspect companion standard reports).

## Pre-committed constants

Frozen in `src/learn/selective.rs` and `scripts/selective/summarize.py`, and recorded in every `grm-selective-v1` file and summary:

| Constant | Value | Role |
|---|---|---|
| `PRIMARY_COVERAGE` | `0.85` | Pre-committed primary target coverage for cross-policy contrasts |
| `COVERAGE_LADDER` | `[1.00, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50]` | Full coverage ladder evaluated per policy |
| `CONFORMAL_ALPHAS` | `[0.01, 0.02, 0.05, 0.10, 0.15, 0.20]` | Class-conditional Mondrian conformal error levels |
| `SPARSE_DENOMINATOR_MIN` | `25` | Minimum class-conditional called denominator for primary medians |
| `CI_ALPHA` | `0.05` | Two-sided 95% exact Clopper-Pearson intervals |
| `JOINT_L2_LAMBDA` | `0.05` | L2 penalty for the strictly convex monotone joint risk model |
| `TIE_RULE` | `splitmix64(fnv1a64(selective-tie/<seed>/<scheme>/<fold>/<sample_pos>))` | Deterministic, label-blind tie-breaking rank with SplitMix64 avalanche finalizer |
| `ALPHA` | `0.05` | Frozen one-sided exact sign-test significance threshold (constant, no CLI override) |
| `TIE_TOL` | `1e-4` | Frozen absolute tie tolerance on paired species VME reductions (constant, no CLI override) |

## Four auditable policies and Mondrian conformal calibration

For every learner (`scm`, `cart`, `rf`, `gbt`, `lasso`) on every outer fold `f`:

1. **`outcome_blind`:** Deterministic label-blind random thinning derived solely from `tie_rank` (FNV-1a 64 finalized with SplitMix64 avalanche mixing). Serves as the baseline comparator testing whether abstention beats random deferral.
2. **`score_margin`:** Margin `|s - 0.5|` calibrated on `s_inner[T_f]` (`t_lo = 0.5 - tau_margin`, `t_hi = 0.5 + tau_margin`), alongside class-conditional Mondrian conformal prediction sets on `s_inner[T_f]` with nonconformity `1 - s` for R and `s` for S. Conformal sets explicitly distinguish `{R, S}` (`conformal_both`, which covers the true label) from `{}` (`conformal_empty`, which does not cover the true label) and report `set_true_label_coverage`. Because `scm` produces binary `{0, 1}` scores (`|s - 0.5| == 0.5` everywhere), ties in `score_margin` fall through to the deterministic label-blind tie rule while `mash_distance` and `margin_plus_distance` provide non-degenerate abstention for `scm`.
3. **`mash_distance`:** Genomic-novelty gate scoring confidence as `-d_outer(u)` with distance threshold `tau_d` calibrated on `d_inner[T_f]`. The cap-distance (`d >= 1.0`, zero shared sketch hashes) exclusion rule binds calibrated calling (`calibrated_operating_point`): under calibrated calling, no cap-distance genome is ever called, and a tie never makes `mash_distance` call more than `k = floor(c * n)` training genomes. Letting `m` be the count of sub-cap training distances (`d < 1.0`), `tau_d = -1.0` when `k == 0` or `m == 0`; when `k >= m`, `tau_d` is set strictly below `1.0` at the midpoint between the largest sub-cap training distance and `1.0` (or the largest sub-cap distance under floating-point adjacency); when `1 <= k < m`, if a tied block spans across rank `k`, the entire tied block is declined (`tau_d` sits strictly below the tied block, or `-1.0` if the tied block starts at index `0`). At call time, calibrated `mash_distance` enforces `d < 1.0` even at `c = 1.0`.
4. **`margin_plus_distance`:** Monotone L2-regularized logistic error-risk model `P(error | m, d) = sigmoid(b0 - w_m * z_m + w_d * z_d)` with `w_m >= 0, w_d >= 0` fit strictly on `(err_inner[i], |s_inner[i] - 0.5|, d_inner[i])` for `i in T_f` (standardization parameters `mean_m, sd_m, mean_d, sd_d` computed strictly on `T_f`; deterministic equal-weight fallback when `T_f` has zero inner errors or zero weight). When calibrating `tau_joint`, cap-distance training genomes (`d >= 1.0`) are excluded from the callable pool, and for every weight (`w_d == 0` with `w_m > 0`, `w_d > 0` with `w_m == 0`, and `w_d > 0` with `w_m > 0`), any tied block spanning the keep rank `k = floor(c * n)` is declined (matching `calibrate_distance_threshold`: `tau_joint` sits strictly above the tied block, or declines all when the tied block starts at index `0`) so calibrated `margin_plus_distance` calls at most `k` training genomes. As with `mash_distance`, the cap-distance exclusion rule binds calibrated calling (`calibrated_operating_point`), where calibrated `margin_plus_distance` declines every genome with `d >= 1.0` as `ood_mash_distance` even at `c = 1.0`. Tests whether genomic distance adds value beyond score margin alone.

## Dual evaluation layers

Every policy reports two strictly separated layers in `grm-selective-v1` JSON:

- **`calibrated_operating_point` (primary layer):** Applies thresholds `(tau_blind, t_lo, t_hi, tau_d, tau_joint)` fit strictly on `T_f` directly to outer test fold `E_f`. Each test genome's call or decline depends only on its own score/distance and the `T_f`-calibrated thresholds; changing another test genome's features, distances, or labels never moves its decision. Under lineage or study shift, achieved test coverage can drift away from the nominal target `c`; this layer exposes that calibration shift directly. In particular, under a study-split cap shift where training folds contain cap-distance (`1.0`) genomes leaving `m < k` sub-cap training genomes (so the calibrated threshold sits above every sub-cap training distance and calls at most `m <= k` on training) while outer test folds contain fewer or zero cap-distance genomes, the calibrated outer test fold can call more than `floor(c * n_test)` asked. On the committed synthetic 240-genome, 16-study, 3-test-fold study-split shift layout (`tests/selective.rs`, `study_split_cap_shift_and_matched_layer_cap_behavior`, `ChaCha8Rng` seed `20261130`, 12 test studies = 180 tested genomes with 0 at cap `1.0`, 2 train-only studies = 30 genomes, and 30 of 150 training genomes at cap `1.0` in folds 1 and 2 so `m = 120 < k = 127`), at `c = 0.85` (153 of 180 asked) calibrated genomes called of 180 are: `scm` (`outcome_blind` 149, `score_margin` 180, `mash_distance` 179, `margin_plus_distance` 179), `cart` (`outcome_blind` 149, `score_margin` 133, `mash_distance` 179, `margin_plus_distance` 120), `rf` (`outcome_blind` 149, `score_margin` 153, `mash_distance` 179, `margin_plus_distance` 175), `gbt` (`outcome_blind` 149, `score_margin` 155, `mash_distance` 179, `margin_plus_distance` 173), and `lasso` (`outcome_blind` 149, `score_margin` 153, `mash_distance` 179, `margin_plus_distance` 172), while the `matched_coverage` layer retains exactly 153 of 180 in all 20 learner-policy cells. Outer null fits for `gbt` and `lasso` abstain with reason `null_fit` under score-dependent policies.
- **`matched_coverage` (secondary layer, out of the primary pass rule):** Retains exactly `floor(c * n_f)` of the same `n_f` outer-fold rows on every outer fold `f` for every policy using only that policy's outer confidence score and the frozen deterministic, label-blind tie rule. The cap-distance (`1.0`) exclusion rule binds calibrated calling (`calibrated_operating_point`) only. In `matched_coverage`, `mash_distance` ranks by `-d_outer(u)`, so every sub-cap genome (`d < 1.0`) strictly outranks every cap-distance genome (`d >= 1.0`) and matched `mash_distance` calls cap-distance genomes only once fewer than `floor(c * n_f)` outer test genomes sit below the cap. By contrast, matched `margin_plus_distance` ranks outer test genomes by its combined confidence score (`w_m * z_m - w_d * z_d - b0`) with no cap exclusion, so a high-margin cap-distance genome can be called before a lower-confidence genome below the cap (even when at least `floor(c * n_f)` outer test genomes sit below the cap), while calibrated `margin_plus_distance` still excludes every cap-distance genome. Because each fold is ranked to retain `floor(c * n_f)`, changing one test genome's features or distances can move other test genomes' declines in this layer (while outer test labels never enter). All `matched_coverage` claims are strictly secondary and excluded from the primary pass rule.

## Per-100 accounting and zero-ID hygiene

Each `(dataset, scheme, learner, policy, target_coverage)` cell and each Mondrian conformal point emits aggregate counts only (zero genome IDs, zero per-genome prediction arrays, zero wall-clock timers):

- **Raw counts:** `n`, `n_r`, `n_s`, `called`, `called_r`, `called_s`, `abstain_r`, `abstain_s`, `tp`, `fp`, `tn`, `fn`, plus `abstain_reasons` (`null_fit`, `ood_mash_distance`, `uncertain_score`, `conformal_both`, `conformal_empty`, `random_thinning`), summing to `abstain_r + abstain_s`.
- **Coverage:** `coverage = called / n`, `coverage_r = called_r / n_r`, `coverage_s = called_s / n_s`, and `set_true_label_coverage` for conformal sets.
- **Both denominators and predictive values with exact 95% Clopper-Pearson CIs:**
  - Among called: `vme_called = fn / (tp + fn)`, `me_called = fp / (tn + fp)`, `npv = tn / (tn + fn)`, `for_s = fn / (tn + fn)`, `ppv = tp / (tp + fp)`, `balanced_accuracy_called`.
  - Over all eligible: `vme_all = fn / n_r`, `me_all = fp / n_s`, plus per-100 accounting (`caught`/`missed`/`deferred` per 100 R; `cleared`/`overcalled`/`deferred` per 100 S).
- **Sparse denominators:** Any rate with denominator `< 25` carries `sparse_denominator: true` and is excluded from primary species medians while raw counts stay recorded.

## CLI usage

Drawn `random` and `lineage` splits:

```bash
grm learn --species <slug> --exp-selective <out_dir>
```

Supplied `--fold-file` splits (`study-whole`, `time`, etc.):

```bash
grm learn --species <slug> --fold-file <plan.json> --fold-out <fold_out> --exp-selective <out_dir>
```

Writes `<out_dir>/<dataset>.<scheme>-s<seed>.selective.json` and logs elapsed time to stderr.

## Species-level cross-split aggregation and pass rule

`scripts/selective/summarize.py` validates `grm-selective-v1` outputs and evaluates the pre-committed contrasts at `c = 0.85` (`score_margin` vs `outcome_blind` and `margin_plus_distance` vs `score_margin` on incremental reduction in `vme_called`):

```bash
python3 -I scripts/selective/summarize.py <selective_dir> --out <summary_dir>
```

- **Sparse-denominator exclusion:** Datasets with `called_r < 25` on either side of a paired contrast are flagged `excluded_sparse = 1` and excluded from species medians and sign tests while raw counts stay recorded in `datasets.tsv`.
- **Species-level paired aggregation:** Each eligible species contributes one value (the median `vme_reduction` across its eligible datasets), classified as `win` (`> TIE_TOL`), `loss` (`< -TIE_TOL`), or `tie` (within `[-TIE_TOL, TIE_TOL]`), with `TIE_TOL = 1e-4` frozen as a constant.
- **Exact split pass rule (`ALPHA = 0.05`, `TIE_TOL = 1e-4` constants):** A split passes iff all four conditions hold: (1) `non_ties > 0`, (2) `wins > losses`, (3) the median across eligible species of species-level `vme_reduction` is strictly greater than `TIE_TOL` (`1e-4`), and (4) the one-sided exact binomial sign test on non-tied species has `p < ALPHA` (`0.05`). The sign test tests direction of paired differences across species, not mean magnitude.
- **Primary claim vs secondary claims (`joint_claims.tsv`):**
  - **Primary claim (`claim_tier = "primary"`):** Exactly one pre-committed primary claim (`calibrated_operating_point` layer, learner `gbt`, contrast `score_margin_vs_outcome_blind` at `c = 0.85`), requiring a pass on **both** `lineage` and `study-whole` splits under the frozen pass rule at `ALPHA = 0.05`.
  - **Secondary claims (`claim_tier = "secondary"`):** All 19 remaining claims (the other four learners on `calibrated_operating_point`, the `margin_plus_distance_vs_score_margin` contrast, and all `matched_coverage` claims) are evaluated together under **Holm-Bonferroni step-down correction** across the 19 intersection-union joint p-values (`joint_p = max(p_lineage, p_study_whole)` when both splits meet the directional, non-tie, and `> TIE_TOL` gates, else `1.0`), emitting `holm_alpha`, `holm_p`, and `secondary_holm_pass`. When two or more secondary claims share an identical `joint_p`, `summarize.py` orders them deterministically by `(layer, learner, contrast)` name order to assign `holm_alpha`; tied pass/fail verdicts do not depend on that tie order. The `matched_coverage` layer is strictly secondary and never enters the primary pass rule.
- **Zero-ID scan:** Passing `--scan-species-json <species.json>` loads every genome ID from the species file and scans all input files and rendered outputs for each genome ID as a literal token, across `_`- and `-`-delimited token segments, and after trimming trailing dots or letter-containing file endings (such as `.fna`, `.tsv`, `.json`, `.gz`) before any output file is written; any hit prints the hit count (never the ID) and exits `1` without writing outputs.
