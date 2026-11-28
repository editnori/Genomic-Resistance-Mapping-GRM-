# MIC AFT and AMR-hybrid evaluation protocol

This page defines the standalone scoring, integrity checks, and predeclared contrasts for the `grm learn --exp-mic` AFT and AMR-hybrid experiments. Both scripts under `scripts/mic-aft/` use Python's standard library only (`python3 -I`) and touch no release report or site output.

## Cohort scope and output discipline

The reused 100-lineage and 28-study BV-BRC cohorts from `docs/mic-comparison.md` are **retrospective internal splits inside one public database, not external validation**. Any agreement threshold such as 0.90 is an adapted research screen and never an applicable FDA validation criterion.

Every output file holds aggregates only: zero genome IDs, zero sequences, and zero gene or element names.

## Arms

`scripts/mic-aft/score.py` supports all nine arms in `grm-mic-plan-result-v1` (evaluation revision 14):

| CLI arm | JSON key | Prediction type | Probabilistic | Program tables |
|---|---|---|---|---|
| `released` | `released` | continuous margin (`rround`) | no | no |
| `ordered` | `ordered` | integer step | no | no |
| `median` | `median` | integer step (B2 lower median) | no | no |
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

Every expected result is verified before any score is written. `checks.tsv` is always written; if any file is missing (exit 2) or any check fails (exit 1), `scores.tsv` and `folds.tsv` are not written and any stale copies in `<out dir>` are removed.

### Integrity checks

1. `exists`: result file is present under `<results dir>`.
2. `format`: `format == "grm-mic-plan-result-v1"`, `evaluation_revision == 14`, and `id` and `species_slug` match `expect.tsv`.
3. `fingerprint`: matches the dataset's release report in `<release dir>/datasets/`, passes via `<probe dir>/<dataset>.lineage-s42.mic.json` when only the curated breakpoint changed, or for lineage seeds 43 to 47 matches the report's non-seed settings and the seed-42 anchor's cohort counts and ordered tested rows.
4. `plan_and_arms`: plan kind/scheme/seed and sorted arm list match `expect.tsv`.
5. `fold_counts`: each fold's `test_mic`, `test_exact`, and `test_resistant` recount from `tested`.
6. `median_check`: each fold's training median equals micbase's B2 lower median recounted from the other folds' exact MICs (when the plan tests every genome with an MIC).
7. `predictions`: every available requested arm predicts every tested row with a valid finite value, and every unavailable or unrequested arm predicts none.
8. `zero_tree_check`: when `amr-plus-k31-resid` is present and available, every scored fold must record `base_arm == "aft-amr"`, finite `sigma > 0`, and non-negative integer `base_trees` and `residual_trees`; when `aft-amr` is also present in the result, `aft-amr` must be available, `amr_plus_k31_resid` must match `aft_amr` on `base_trees == trees` and IEEE-754 64-bit bit-equal `sigma` and `base_val_nll == val_nll` (frozen Stage-1 fit), and in every fold with `residual_trees == 0`, `val_nll` and every tested row's prediction must match `aft_amr` bit for bit (distinguishing `-0.0` from `+0.0` and `1 ULP`) before rounding.
9. `nll_check`: for every available probabilistic arm (`aft`, `aft-amr`, `linear-aft-amr`, `amr-plus-k31-resid`), Python requires finite positive `sigma`, finite non-negative `val_nll` (plus finite non-negative `base_val_nll` for `amr-plus-k31-resid` and finite positive `lambda` for `linear-aft-amr`), and independently recomputes the overflow-free Logistic-AFT interval NLL from `src/learn/gbt.rs`:
   - `AtMost(v)`: `softplus(-((v + 0.5 - f) / sigma))`
   - `Above(v)`: `softplus(((v + 0.5 - f) / sigma))`
   - `Exact(v)`: `max(0.0, softplus((v - 0.5 - f) / sigma) + softplus(-((v + 0.5 - f) / sigma)) - math.log(-math.expm1(-1.0 / sigma)))`
   Each scored fold's recomputed mean NLL must match JSON `test_nll` within `1e-9`, with all predictions finite.
10. `program_check`: whenever any AMR arm (`aft-amr`, `linear-aft-amr`, `amr-plus-k31-resid`) is listed in `arms`, `program_inputs` must be present with keys restricted to the exact 9-key allowlist (`column`, `rows`, `tables_read`, `tables_sha256`, `program_names_seen`, `program_names_out_of_range`, `program_names_collapsed`, `program_rows`, and optional `catalog_version`), with `tables_read == samples`, non-negative integers for all four required count fields, a 64-character lowercase hexadecimal `tables_sha256`, `column` in `{symbol, subclass, class}`, and `rows` in `{amr, all}`.

### Outputs of `score.py`

- `checks.tsv`: one row per expected file with all ten checks and overall `ok` (`yes` or `no`).
- `scores.tsv`: one row per `(dataset, split, seed, arm)` holding:
  - primary `ea_exact`, `ea_exact_count`, `ea_exact_n` (MIC values only);
  - censor-stratified agreement `ea_all`, `ea_atmost`, `ea_above` with counts and denominators;
  - held-out `interval_nll` overall and by censor type (`exact`, `atmost`, `above`) with denominators for probabilistic arms (blank for non-probabilistic arms);
  - category agreement, very major error rate, and major error rate with explicit `ea_exact_reads` and `category_reads` labels.
- `folds.tsv`: per-fold (and per-study-fold) breakdown for every `(dataset, split, seed, fold, arm)` recording `test_mic`, `test_exact`, `test_atmost`, `test_above`, `ea_exact_count`, `ea_exact_n`, `interval_nll`, `sigma`, `lambda`, `trees`, `residual_trees`, `holdout_unit`, `holdout_groups`, and `holdout_fallback`.

## Step 2: Predeclared contrasts (`compare.py`)

```
python3 -I scripts/mic-aft/compare.py --out DIR --suite <stage1|stage2|all> [--results N] [--lineage N] [--study N] [--species N] SCORE_DIR...
```

Each `SCORE_DIR` holds `checks.tsv` and `scores.tsv` from `score.py`, with `expect.tsv` in its parent folder. The script stops (exit 2) and writes nothing on any missing, extra, or duplicate row, any check row with `ok != "yes"`, any missing required seed or arm for the chosen suite, or any mismatched command-line total.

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

- **Primary metric (`pairs.tsv`)**: EA-exact as an exact `Fraction` three-draw mean over paired seeds 42, 43, and 44 (and 45, 46, and 47 for `twin`). A dataset enters a contrast only when both sides are defined at all three paired draws on identical test rows; excluded datasets are logged in `left_out.tsv` with explicit reasons and no seed is imputed or dropped.
- **Practical margin**: `SAME = Fraction(1, 50)` (`0.02`). A dataset difference strictly above `+0.02` counts as `better`, strictly below `-0.02` as `worse`, and inside `[-0.02, +0.02]` as `same`.
- **Species-cluster 95% interval**: 4,000 resamples of species with replacement using `random.Random` seeded with `"micaft-20261128|<suite>|<split>|<pair>|<metric>"`, taking the 101st and 3,900th sorted resample medians.
- **Multiplicity**: one-sided exact binomial sign test (`better` over `better + worse`, excluding `same`), with Holm step-down adjustment across the predeclared lineage family (`C0` to `C4` for `stage1`, `C5` to `C7` for `stage2`, `C0` to `C7` for `all`). Study-split contrasts are reported beside them without deciding.
- **Secondary probabilistic contrasts (`nll_pairs.tsv`)**: computed for contrasts where both sides are probabilistic (`C5`, `C6`, `C7`). Reports `nll_reduction = second_nll - first_nll` so positive values mean the first arm achieves lower held-out interval NLL, classifying `improved` (`> 0`), `tied` (`== 0`), and `worsened` (`< 0`) at exact zero with no practical margin (in contrast to EA-exact's `0.02` same band), together with median reduction, species-cluster 95% CI, and one-sided sign-test p-value (explicitly marked secondary).
- **Censor-type breakdown (`censor_summary.tsv`)**: per split and arm, median and pooled agreement and interval NLL over `All`, `Exact`, `AtMost`, and `Above` test rows.
- **Other outputs**: `datasets.tsv` (one aggregate row per dataset and split), `left_out.tsv` (explicit exclusion log), and `summary.txt` (human-readable digest stating the retrospective internal split scope).

Tests: `tests/mic_aft/` on synthetic cohorts and results only.
