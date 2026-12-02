# MIC AFT and AMR-hybrid evaluation protocol

This page defines the standalone scoring, integrity checks, and predeclared contrasts for the `grm learn --exp-mic` AFT and AMR-hybrid experiments. Both scripts under `scripts/mic-aft/` use Python's standard library only (`python3 -I`) and touch no release report or site output.

## Cohort scope and output discipline

The reused 100-lineage and 28-study BV-BRC cohorts from `docs/mic-comparison.md` are **a retrospective split inside one database, for research use, not external validation**. Any agreement threshold such as 0.90 is an adapted research screen and never an applicable FDA validation criterion.

A run on real results is a separate plan, fixed by a lead ruling before its count.

Every output file holds aggregates only: zero genome IDs, zero sequences, zero gene or element names, and zero free-text strings copied from results. Any figure computed over fewer than 10 genomes is blank.

## Arms

`scripts/mic-aft/score.py` supports all nine arms in `grm-mic-plan-result-v1` (evaluation revision 14):

| CLI arm | JSON key | Prediction type | Probabilistic | Program tables |
|---|---|---|---|---|
| `released` | `released` | continuous margin (`rround`) | no | no |
| `ordered` | `ordered` | integer step (`i32`) | no | no |
| `median` | `median` | integer step (`i32`, B2 lower median) | no | no |
| `grouped-holdout` | `grouped_holdout` | continuous margin (`rround`) | no | no |
| `censored-screen` | `censored_screen` | continuous margin (`rround`) | no | no |
| `aft` | `aft` | continuous margin (`rround`) | yes | no |
| `aft-amr` | `aft_amr` | continuous margin (`rround`) | yes | yes |
| `linear-aft-amr` | `linear_aft_amr` | continuous margin (`rround`) | yes | yes |
| `amr-plus-k31-resid` | `amr_plus_k31_resid` | continuous margin (`rround`) | yes | yes |

Continuous margins are converted to dilution steps with Rust `f64::round` (nearest integer, half away from zero) before computing essential agreement or calling resistant above each fold's training breakpoint `r_above`.

## Step 1: Integrity checks and scoring (`score.py`)

```
python3 -I scripts/mic-aft/score.py <expect.tsv> <results dir> <release dir> <out dir> [<probe dir>]
```

`<expect.tsv>` carries the columns `dataset`, `species_slug`, `antibiotic`, `split`, `plan`, `seed`, `arms`, and `file`, with no repeated `(dataset, split, seed)` row. Stale `checks.tsv`, `scores.tsv`, and `folds.tsv` in `<out dir>` are removed first, before any input file is read. Every expected result is verified before any score is written, and every read, UTF-8, JSON, or schema error becomes a clean failed check or exit without a Python traceback. `checks.tsv` is written whenever `<expect.tsv>` is valid; wrong argument count prints usage and exits 3, a missing expected result file or an unreadable or invalid `<expect.tsv>` exits 2, and an unreadable result file, an unreadable release report, or any other failed check exits 1, leaving `scores.tsv` and `folds.tsv` unwritten.

### Integrity checks

The checks show that a result agrees with itself, with its `expect.tsv` row and with the release report, and they do not show who wrote the file.

1. `exists`: result file is present under `<results dir>`.
2. `format`: valid JSON object containing all required top-level keys and restricted to the exact top-level key allowlist from `src/analysis.rs` (a missing required key such as `unavailable` or any unexpected extra key is refused), `format == "grm-mic-plan-result-v1"`, `evaluation_revision == 14`, non-negative `i32` cohort counts, finite non-negative `seconds`, valid `eval_config` restricted to the exact key allowlists and field types of `EvalConfig`, `ForestParams`, `GbtParams`, and `TieRule` in `src/learn/` (refusing unknown keys and arbitrary text on both result and release report), valid optional unavailable strings, and `id`, `species_slug`, and non-empty string `antibiotic` matching `expect.tsv`.
3. `fingerprint`: requires a 16-character lowercase hexadecimal `input_fingerprint` on every result, and matches the dataset's release report in `<release dir>/datasets/`, passes via `<probe dir>/<dataset>.lineage-s42.mic.json` when only the curated breakpoint changed, or for lineage seeds 43 to 47 matches the report's non-seed settings and the seed-42 anchor's cohort counts and ordered tested rows.
4. `plan_and_arms`: `plan` keys match the exact variant allowlist (`kind`/`seed` for lineage, `kind`/`scheme`/`fold_file_sha256` with a 64-character lowercase hexadecimal SHA-256 for study), plan kind/scheme/seed and sorted arm list match `expect.tsv`, with no duplicate arms. A lineage plan's `seed` must equal the result's `eval_config.seed`, the value `grm` sets it from. Inside one dataset, study results that give 2 schemes for one `fold_file_sha256` all fail, since `grm` sets a study plan's scheme and digest from the one fold file it loads. One fold file run twice gives one scheme and passes.
5. `fold_counts`: each tested row and fold holds all required keys (including `breakpoint`) and is restricted to its exact key allowlist from `src/learn/micplan.rs` and `src/curate.rs` (fold, `tested` row, `breakpoint`, `holdout`, `screen`/`base_screen`, and every per-arm fold object), `log2` and `r_above` lie in signed 32-bit integer (`i32`) bounds, each fold's `test_mic`, `test_exact`, and `test_resistant` recount from `tested`, every `screen`/`base_screen` object checks integer sample/pair counts (`fit_samples`, `comparable_samples`, `comparable_pairs`), every per-arm fold object requires finite positive `sigma`/`lambda` and non-negative `i32` tree counts where that arm writes them, and every `holdout.unit` and `holdout.fallback` belongs to the writer's closed allowlists in `src/learn/micplan.rs` and `src/analysis.rs`.
6. `median_check`: verifies `n_mic` against the dataset's release report (`n_mic == report_n_mic` on lineage splits, `n_mic <= report_n_mic` on study splits), checks every tested row's median against its fold's median always (even when a study plan includes train-only MIC genomes so `sum(test_mic) < n_mic`), verifies `train_mic + test_mic == n_mic` and `train_exact + test_exact == n_exact`, and when every used MIC genome is tested recounts each fold's training median against micbase's B2 lower median from the other folds' exact MICs.
7. `predictions`: every available requested arm predicts every tested row with a valid finite value (`i32` for `ordered` and `median`; finite IEEE `f64` for continuous arms), and every unavailable or unrequested arm predicts none.
8. `zero_tree_check`: when `amr-plus-k31-resid` is present and available, every scored fold must record `base_arm == "aft-amr"`, finite `sigma > 0`, and non-negative integer `base_trees` and `residual_trees`; when `aft-amr` is also present in the result, `aft-amr` must be available, `amr_plus_k31_resid` must match `aft_amr` on `base_trees == trees` and IEEE-754 64-bit bit-equal `sigma` and `base_val_nll == val_nll` (frozen Stage-1 fit), and in every fold with `residual_trees == 0`, `val_nll` and every tested row's prediction must match `aft_amr` bit for bit (distinguishing `-0.0` from `+0.0` and `1 ULP`) before rounding.
9. `nll_check`: for every available probabilistic arm (`aft`, `aft-amr`, `linear-aft-amr`, `amr-plus-k31-resid`), Python requires finite positive `sigma`, finite non-negative `val_nll` (plus finite non-negative `base_val_nll` for `amr-plus-k31-resid` and finite positive `lambda` for `linear-aft-amr`), and independently recomputes the overflow-free Logistic-AFT interval NLL from `src/learn/gbt.rs`:
   - `AtMost(v)`: `softplus(-((v + 0.5 - f) / sigma))`
   - `Above(v)`: `softplus(((v + 0.5 - f) / sigma))`
   - `Exact(v)`: `max(0.0, softplus((v - 0.5 - f) / sigma) + softplus(-((v + 0.5 - f) / sigma)) - math.log(-math.expm1(-1.0 / sigma)))`
   Each scored fold's recomputed mean NLL must match JSON `test_nll` within `1e-9`, with all predictions finite. Dataset-level held-out `interval_nll` (overall and per censor stratum) is **pooled over the test rows** rather than averaged across fold means.
10. `program_check`: whenever any AMR arm (`aft-amr`, `linear-aft-amr`, `amr-plus-k31-resid`) is listed in `arms`, `program_inputs` must be present with keys restricted to the exact 9-key allowlist (`column`, `rows`, `tables_read`, `tables_sha256`, `program_names_seen`, `program_names_out_of_range`, `program_names_collapsed`, `program_rows`, and optional `catalog_version_sha256`, the 64-character lowercase hexadecimal SHA-256 of the version text with outer white space trimmed, refused as null or as any other text), with `tables_read == samples`, non-negative `i32` integers for all four required count fields, a 64-character lowercase hexadecimal `tables_sha256`, `column` in `{symbol, subclass, class}`, and `rows` in `{amr, all}`; when no AMR arm is listed, `program_inputs` must be absent or null.

### Outputs of `score.py`

- `checks.tsv`: one row per expected file with all ten checks and overall `ok` (`yes` or `no`).
- `scores.tsv`: one row per `(dataset, split, seed, arm)` taking `antibiotic` from `expect.tsv`, writing `unavailable` strictly as `yes` or `no`, blanking any figure (count, rate, or NLL) computed over fewer than 10 genomes, and holding:
  - primary `ea_exact`, `ea_exact_count`, `ea_exact_n` (MIC values only);
  - censor-stratified agreement `ea_all`, `ea_atmost`, `ea_above` with counts and denominators;
  - held-out `interval_nll` **pooled over the test rows**, overall and by censor type (`exact`, `atmost`, `above`) with denominators for probabilistic arms (blank for non-probabilistic arms);
  - category agreement, very major error rate, and major error rate with explicit `ea_exact_reads` and `category_reads` labels. When any scored fold lacks a training breakpoint (`breakpoint` is null), `folds_without_breakpoint` counts those folds, all three category figures and their numerator counts (`category_agreement`, `category_count`, `very_major_rate`, `very_major_count`, `major_rate`, `major_count`) are blank, and the denominators (`category_n`, `very_major_n`, `major_n`) still count every scored test row.
- `folds.tsv`: per-fold (and per-study-fold) breakdown for every `(dataset, split, seed, fold, arm)` taking `antibiotic` from `expect.tsv`, writing `unavailable` strictly as `yes` or `no`, omitting censor-stratum columns, and recording `test_mic`, overall `ea_all_count`, `ea_all`, and `interval_nll` (all blank whenever `test_mic < 10`), `sigma`, `lambda`, `trees`, and `residual_trees` (each copied only for arms whose form writes it), `holdout_unit`, `holdout_groups`, and `holdout_fallback` (from the closed allowlists only).

## Step 2: Predeclared contrasts (`compare.py`)

```
python3 -I scripts/mic-aft/compare.py --out DIR --suite <stage1|stage2|all> [--results N] [--lineage N] [--study N] [--species N] SCORE_DIR...
```

Each `SCORE_DIR` holds `checks.tsv` and `scores.tsv` from `score.py`, with `expect.tsv` in its parent folder. The script stops (exit 2) and writes nothing on any missing, extra, or duplicate row, any check row with `ok != "yes"`, any missing required seed or arm for the chosen suite, any stratum denominator or count sum inconsistency (`ea_exact_n + ea_atmost_n + ea_above_n == ea_all_n` and counts consistent with `ea_all_count`), any cohort count mismatch across arms at the same `(dataset, split, seed)`, any invalid UTF-8, non-ASCII count, or non-ASCII/non-finite NLL cell, or any mismatched command-line total.

### Contrast suites

| Suite | Contrast | Formula (`first - second`) | Role |
|---|---|---|---|
| `stage1`, `all` | `C0` | `twin - released` | null seed control (seeds 45-47 vs 42-44) |
| `stage1`, `all` | `C1` | `grouped-holdout - released` | split-before-screening and grouped inner holdout |
| `stage1`, `all` | `C2` | `censored-screen - grouped-holdout` | Gehan-Wilcoxon interval screening |
| `stage1`, `all` | `C3` | `aft - censored-screen` | interval-censored Logistic-AFT objective |
| `stage1`, `all` | `C4` | `aft - median` | AFT versus training median baseline |
| `stage2`, `all` | `C5` | `aft-amr - aft` | AMRFinderPlus features versus 31-mers under AFT |
| `stage2`, `all` | `C6` | `linear-aft-amr - aft-amr` | additive linear AFT versus AFT-GBT on AMR calls |
| `stage2`, `all` | `C7` | `amr-plus-k31-resid - aft-amr` | 31-mer residual trees on frozen Stage-1 `aft-amr` |

### Statistical rules

- **Primary metric (`pairs.tsv`)**: EA-exact as an exact `Fraction` three-draw mean over paired seeds 42, 43, and 44 (and 45, 46, and 47 for `twin`). A dataset enters a contrast only when both sides are defined at all three paired draws on identical test rows (with at least 10 genomes per draw); excluded datasets are logged in `left_out.tsv` with explicit reasons and no seed is imputed or dropped.
- **Practical margin**: `SAME = Fraction(1, 50)` (`0.02`). A dataset difference strictly above `+0.02` counts as `better`, strictly below `-0.02` as `worse`, and inside `[-0.02, +0.02]` as `same`.
- **Species-cluster 95% interval**: 4,000 resamples of species with replacement using `random.Random` seeded with `"micaft-20261128|<suite>|<split>|<pair>|<metric>"`, sorting species slugs alphabetically and making one `rng.randrange(len(species))` draw per species in each resample, then taking the 101st and 3,900th sorted resample medians.
- **Multiplicity**: one-sided exact binomial sign test (`better` over `better + worse`, excluding `same`). The **one deciding family** is the **8 lineage contrasts read together (`C0` to `C7`, under `--suite all`)** with Holm step-down adjustment at constant level **`0.05`** (`ALPHA = Fraction(1, 20)`; no CLI option changes this level), printed in `holm_p` and `holm_below_0.05` (`secondary_holm_p` and `secondary_holm_below_0.05` are blank under `--suite all`). Stage-only suites (`--suite stage1` across its 5 lineage contrasts and `--suite stage2` across its 3 lineage contrasts) leave `holm_p` and `holm_below_0.05` blank and print their stage-subset Holm values in the secondary columns `secondary_holm_p` and `secondary_holm_below_0.05` without deciding (at the same constant level `0.05`). Study-split contrasts are reported beside them without deciding (all Holm columns blank).
- **Secondary probabilistic contrasts (`nll_pairs.tsv`)**: computed for contrasts where both sides are probabilistic (`C5`, `C6`, `C7`), using each draw's held-out `interval_nll` **pooled over the test rows**. Reports `nll_reduction = second_nll - first_nll` so positive values mean the first arm achieves lower held-out interval NLL, classifying `improved` (`> 0`), `tied` (`== 0`), and `worsened` (`< 0`) at exact zero with no practical margin (in contrast to EA-exact's `0.02` same band), together with median reduction, species-cluster 95% CI, and one-sided sign-test p-value (explicitly marked secondary).
- **Censor-type breakdown (`censor_summary.tsv`)**: per split and arm, median and pooled agreement and held-out interval NLL (pooled over the test rows) across `All`, `Exact`, `AtMost`, and `Above` test rows.
- **Other outputs**: `datasets.tsv` (one aggregate row per dataset and split, taking `antibiotic` from `expect.tsv`), `left_out.tsv` (explicit exclusion log), and `summary.txt` (human-readable digest stating that these cohorts are a retrospective split inside one database, for research use, not external validation).

Tests: `tests/mic_aft/` on synthetic cohorts and results only.
