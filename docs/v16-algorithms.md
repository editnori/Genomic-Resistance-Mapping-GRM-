# v16 opt-in algorithm suite

An opt-in specification and architecture record, off by default, for six Rust algorithm and audit components planned beside Revision 14: `staged_resid` (with `--exp-inputs` and study-ID plumbing), `burden_neighborhood`, `delta_mic_sister` (with Newick and UPGMA utilities), `bundle_report`, `tobit_mic` (with crossed random effects), and `mic_forensics`.

Without the opt-in flags or standalone subcommands of these components, `grm curate`, `grm count`, `grm structure`, `grm matrix`, `grm learn`, `grm report`, `grm predict`, and `grm export` stay unchanged byte for byte (apart from wall-clock timers). `EVALUATION_REVISION` stays `14` and `REPORT_SCHEMA` stays `2`. No Revision 14 dataset report, release index, or dashboard file is altered.

Any split on BV-BRC or NCBI Pathogen Detection cohorts is a retrospective split inside public databases, for research use, not external or clinical validation. Adapted research screens such as VME <= 1.5%, ME <= 3%, or essential agreement >= 90% are never applicable FDA or regulatory clearance criteria. This document defines the six components, their Revision 14 isolation guarantees, and their epistemic boundaries. No real-cohort v16 evaluation has been read here; any real-cohort run requires a separate fixed evaluation plan before scores are opened.

## Four-tier evidence boundary

Every claim made about any v16 component must stay strictly inside the tier of evidence that supports it. Passing a lower tier never implies a higher tier.

| Tier | Evidence source | What it can establish | What it cannot establish |
| --- | --- | --- | --- |
| 1. Software and planted-fault tests | Unit tests, integration tests, determinism checks, flag-off parity checks, fail-closed input tests, and planted-fault leakage runners on synthetic fixtures. | Code correctness, numerical stability, schema fidelity, zero-ID hygiene, and anti-leakage contract enforcement on test fixtures. | Predictive accuracy, calibration, or stability on real bacterial isolates. |
| 2. Synthetic simulation properties | Controlled synthetic generators with known ground truth (clonal blocks, planted additive or nonlinear effects, censored dilution series, crossed lineage and study offsets, sister-clade MIC jumps). | Parameter identifiability, bias/variance tradeoffs, finite-sample recovery, and failure modes under explicit modeling assumptions. | That real isolate collections or public AST repositories satisfy those generative assumptions. |
| 3. Retrospective real-cohort benchmarks | Predeclared evaluations on retrospective BV-BRC splits (`random`, `lineage`, `study-whole`, `time`) or retrospective cross-database cohorts (such as NCBI Pathogen Detection) with group isolation, species-clustered intervals, and family-wise multiplicity control. | Comparative retrospective predictive performance under the tested split, eligibility, and label-consolidation rules. | Prospective performance, clinical utility, regulatory validity, or biological causality. |
| 4. Validated biological or causal explanations | Experimental biology outside GRM (for example, allelic exchange, complementation, site-directed mutagenesis, or prospective mechanistic assays). | Causal resistance mechanisms, gene function, additivity, or epistasis. | **Explicitly not claimed** from retrospective models, residual attributions, neighborhood burdens, sister-clade contrasts, variance components, or forensic flags alone. |

In observational isolate collections, genomic features that correlate with resistance or MIC shifts can reflect clonal hitchhiking, mobile-element co-carriage, recombination tracts, laboratory panel truncation, or study-specific testing conventions. Predictive improvement on held-out folds does not turn a feature, neighborhood, contrast, or coefficient into a validated biological mechanism.

## Component overview

| Component | Problem addressed | Opt-in surface and Revision 14 isolation | Primary leakage and contract boundary |
| --- | --- | --- | --- |
| `staged_resid` + `--exp-inputs` / study-ID plumbing | Two-stage residual modeling over known-catalog or program calls plus sequence features, with study-aware grouped inner splits. | Opt-in `--exp-inputs` / `grm learn` experimental path; writes no Revision 14 report and preserves existing C3 arms and flags. | Stage 1 fit, study-group mapping, Stage-2 residual screening, and early stopping read outer training fold `T_f` only; zero residual steps match Stage 1 bit for bit. |
| `burden_neighborhood` | Collapsing sparse local sequence variation below the per-k-mer support floor into compact neighborhood burden features. | Opt-in feature representation; leaves default K31 matrices (`grm matrix`) and Revision 14 learners untouched. | Label-free neighborhood definitions, or cutpoints/filters fitted strictly on `T_f`; outer test genomes are projected onto frozen `T_f` definitions only. |
| `delta_mic_sister` + Newick/UPGMA | Deterministic UPGMA/Newick tree interchange and phylogenetically paired sister-clade MIC contrasts respecting censoring bounds. | Opt-in tree/contrast utilities beside `src/cluster.rs`; leaves `grm structure` and `structure.json` unchanged. | Strict fail-closed Newick parser; contrasts inside CV pair only genomes wholly within `T_f`; censored bounds are never turned into fabricated point differences. |
| `bundle_report` | Self-verifying, zero-ID provenance bundle aggregating multi-arm evaluation artifacts with cryptographic receipts. | Opt-in standalone builder writing to caller-specified output; read-only over Revision 14 reports. | Fails closed on revision mismatch, missing or altered input SHA-256 receipts, non-finite floats, or genome-ID leakage before writing. |
| `tobit_mic` + Crossed RE | Interval-censored Gaussian Tobit MIC regression with crossed lineage and study/BioProject random intercepts. | Opt-in MIC model isolated from `src/learn/lasso.rs`, `src/learn/gbt.rs`, and `src/learn/eval.rs` production paths. | Overflow-free log-space Gaussian interval likelihood; variance components fit strictly on `T_f`; unseen test lineages/studies receive zero random effect. |
| `mic_forensics` | Read-only audit of MIC censoring saturation, panel heterogeneity, MIC-versus-call discordance, and study concentration. | Opt-in diagnostic audit; never mutates `curated/` or `results/` and never silently drops or relabels genomes. | Aggregate zero-ID outputs respect minimum-cell rules; discrepancies between readings are flagged for review without declaring which reading is erroneous. |

## 1. `staged_resid` and `--exp-inputs` / study-ID plumbing

**Revision 14 motivation.** In block C3 ([input-arms-result.md](input-arms-result.md)), AMRFinderPlus program calls alone (`program`) met conditions 1 to 5 on 203 of 204 datasets, whereas flat concatenation (`k31-program`) failed (0 of 5 learners carried it). In [stage3-result.md](stage3-result.md), combining a program-call stage into the Revision 15 candidate raised the number of datasets finding fewer resistant observations than the release's best learner from 16 to 45 on 242 datasets, failing the fourth condition. At the same time, [mechanism-year-result.md](mechanism-year-result.md) showed that k-mer learners recover resistant genomes that GRM's known-gene rule leaves uncalled, and `amr-plus-k31-resid` in [mic-plan.md](mic-plan.md) demonstrated a frozen-Stage-1 residual boosting design for MIC.

**Design.** `staged_resid` separates known-feature baseline modeling from high-dimensional genomic residual modeling inside each outer training fold `T_f`:

1. **Stage 1 (constrained base fit).** Fits a baseline model on constrained catalog or AMRFinderPlus program features strictly on `T_f`, using copy-connected grouped inner splits (lineages on lineage plans, or study/BioProject groups when study-ID plumbing is active). Stage-1 parameters and base margins are frozen before any high-dimensional sequence block is inspected.
2. **Stage 2 (residual screening and bounded update).** Screens sequence candidates (such as K31) on the inner fitting subset against the frozen Stage-1 residuals and fits a residual learner early-stopped from zero residual contribution on the grouped inner validation subset. When zero residual steps improve grouped validation loss beyond tolerance, predictions reproduce Stage 1 bit for bit.
3. **Study-ID plumbing.** Loads read-only genome-to-study/BioProject mappings (from an explicit caller-supplied mapping file or `bioproject_accession` in `bvbrc/genomes.jsonl`, mirroring the grouped holdout plumbing in [mic-plan.md](mic-plan.md)) and propagates copy-connected study groups into grouped inner holdouts and `--exp-inputs` / `--fold-file` runs without modifying `genomes.jsonl` or default Revision 14 splits.

**Guards.** Outer test genomes (`E_f`) never enter Stage-1 fitting, study-group inner splitting, Stage-2 candidate selection or screening, or residual stopping. Missing cohort coverage, duplicate conflicting genome-to-study entries, symlinks, or malformed tables fail closed before any fit. Existing C3 arms (`program`, `k31-program`, `k31-counts`, `k31-aa`, `unitigs`), their CLI mutual-exclusion rules, and `scripts/c3-inputs/planted_faults.py` source anchors stay unchanged.

**What it does not claim.** A Stage-2 residual feature that improves held-out retrospective score over Stage 1 identifies statistical variance left unexplained by Stage 1 in the cohort; it does not establish a novel causal resistance gene or rule out mislabelled or lineage-confounded residual signal.

## 2. `burden_neighborhood`

**Revision 14 motivation.** Block D0 in [refit-result.md](refit-result.md) showed that no single 31-mer row tracked the AMRFinderPlus program's call on training genomes for 107 of 177 miss pairs, and block C8 showed median cross-fold feature overlap of 0.050 to 0.183 per learner on lineage folds. Allelic heterogeneity, rare point mutations, and local sequence variants scatter signal across multiple low-support 31-mers that fall below the cohort support floor `max(3, n / 200)` ([point-mutation-plan.md](point-mutation-plan.md), [lineage-curve-result.md](lineage-curve-result.md)).

**Design.** `burden_neighborhood` aggregates sparse local sequence departures or rare variant/k-mer indicators within defined genomic loci or de Bruijn graph neighborhoods into compact burden features (presence indicators, capped counts, or training-quantile bins) before model fitting. Structural neighborhood definitions are constructed label-free; any rarity ceiling, frequency threshold, cutpoint, or collapsing rule that depends on cohort statistics is fitted strictly on `T_f` and applied read-only to `E_f`.

**Guards.** Copy-connected groups, lineages, and study splits stay intact; flipping or altering outer test labels or outer test features cannot change `T_f` neighborhood definitions, thresholds, or selected burden columns. Aggregate metadata outputs contain counts only (zero genome IDs, zero raw sequences, and zero free-text sequence names leaked into aggregate summaries).

**What it does not claim.** Predictive weight on a neighborhood burden feature reflects cohort-level association across that sequence neighborhood, not proof that every collapsed variant is functional, deleterious, or causally responsible for resistance.

## 3. `delta_mic_sister` and Newick/UPGMA

**Revision 14 motivation.** [matched-accuracy.md](matched-accuracy.md) showed that predictive signal remains inside lineage-and-study-matched groups (75.1% pairwise ranking across 2,783 groups), whereas whole-cohort MIC regression on unseen lineages was not shown better than the training median in [mic-comparison.md](mic-comparison.md) (47 better, 19 same, 34 worse across 100 datasets, with no species interval above zero). `src/cluster.rs` already builds bottom-`s` MinHash Mash distance matrices and deterministic O(n^2) UPGMA (`average_linkage`) merge trees (`Merge { a, b, height, size }`).

**Design.** This component pairs deterministic tree interchange with phylogenetically paired MIC contrast estimation:

1. **Newick and UPGMA utilities.** Serializes `cluster::average_linkage` merges into canonical Newick strings with deterministic child ordering and non-negative finite branch lengths, and parses caller-supplied Newick trees into validated rooted tree structures.
2. **Sister-clade MIC contrasts (`delta_mic_sister`).** Traverses sister leaves and sister clades in the tree to measure phylogenetically paired log2-MIC shifts while strictly respecting censoring operators (`Exact`, `AtMost`, `Above`). When censoring intervals overlap or are unbounded on the compared side, the contrast records an unresolvable/bounded interval rather than inventing a finite point difference. When used inside cross-validation, all contrast pairs are restricted wholly to `T_f`.

**Guards.** The Newick parser fails closed on malformed syntax, duplicate leaf labels, empty trees, negative or non-finite (`NaN`/`Inf`) branch lengths, or unresolved topology errors. Tree traversal and tie-breaking are deterministic across runs and thread counts. MinHash UPGMA dendrograms summarize overall k-mer sketch distance and are explicitly distinguished from recombination-aware core-genome maximum-likelihood phylogenies.

**What it does not claim.** Sister-clade contrasts narrow broad clonal confounding relative to unstratified association, but observational MIC jumps between closely related isolates can still reflect linked hitchhiking loci, mobile genetic elements, recombination blocks, or laboratory assay differences, and do not prove single-variant causality.

## 4. `bundle_report`

**Revision 14 motivation.** GRM evaluations emit separate artifacts across splits (`random`, `lineage`, `study-whole`, `time`), five classifiers, MIC arms, selective-calling runs, and provenance audits ([release-summary.md](release-summary.md), [selective-calling.md](selective-calling.md), [mic-aft-protocol.md](mic-aft-protocol.md)). Comparing experimental arms across components requires one auditable summary contract with cryptographic receipts and strict zero-ID verification.

**Design.** `bundle_report` compiles Revision 14 reports and opt-in v16 component outputs into a deterministic, schema-versioned summary bundle written to a caller-specified output path. Each bundle records:

- explicit schema version and `evaluation_revision` (pinned to `14` for Revision 14 companion inputs);
- SHA-256 digests of every input artifact (normalizing only declared non-deterministic wall-clock fields where specified);
- split provenance, cohort and denominator counts, and explicit sparse-denominator flags;
- explicit epistemic scope fields marking the bundle as retrospective research output with no external or clinical validation claim.

**Guards.** Strictly read-only over Revision 14 reports and `data/report/`; never writes to `report/index.json` or `report/datasets/*.json`. Fails closed before writing on revision mismatches, missing companion digests, unknown schema versions, non-finite numbers (`NaN`/`Inf`), symlink traversal outside declared roots, or genome-ID tokens detected in aggregate fields. Serialization is byte-for-byte deterministic across repeated runs and thread counts.

**What it does not claim.** A verified bundle certifies internal provenance and accounting consistency among its recorded input files; it does not certify model generalization, biological validity, or clinical readiness.

## 5. `tobit_mic` and Crossed RE

**Revision 14 motivation.** Quantitative MIC values in BV-BRC are interval- and boundary-censored on two-fold dilution panels (`Exact(v)` on `[v - 0.5, v + 0.5]`, `AtMost(v)` on `(-inf, v + 0.5]`, `Above(v)` on `(v + 0.5, +inf)`) and exhibit crossed, non-nested clustering by both **lineage** (shared genetic background) and **study / BioProject** (shared assay protocol, panel limits, and sampling frame), as established in [mic-plan.md](mic-plan.md), [mic-aft-protocol.md](mic-aft-protocol.md), and [study-split.md](study-split.md).

**Design.** `tobit_mic` implements an interval-censored Gaussian Tobit regression with crossed random intercepts:

```text
Y*_i = beta_0 + x_i^T beta + u_{lineage(i)} + v_{study(i)} + eps_i
u_g ~ N(0, sigma_lineage^2),  v_s ~ N(0, sigma_study^2),  eps_i ~ N(0, sigma_eps^2)
```

- **Overflow-free interval likelihood.** Evaluates Gaussian interval and tail log-probabilities (`Exact`, `AtMost`, `Above`) in log space with stable tail asymptotics so extreme standardized residuals never underflow to zero probability.
- **Crossed random-effects estimation.** Estimates penalized fixed genomic effects `beta` jointly with crossed lineage and study random-intercept variance components `(sigma_lineage^2, sigma_study^2, sigma_eps^2)` strictly on `T_f`.
- **Fold-safe held-out prediction.** On outer test fold `E_f`, unseen lineage clusters and unseen studies receive zero random effect (`u = 0`, `v = 0`), yielding population-level fixed-effect predictions without leaking test-fold study or lineage intercepts.

**Guards.** Implemented in a standalone module isolated from `src/learn/lasso.rs`, `src/learn/gbt.rs`, and `src/learn/eval.rs` production paths so production fits and machine-code layout remain untouched. Standardization, feature screening, hyperparameter tuning, and variance-component estimation read `T_f` alone. Degenerate or one-sided censored folds, non-finite updates, or non-converged solves fail closed or return an explicit unavailable/fallback status rather than silent diverging estimates.

**What it does not claim.** Estimated variance shares `(sigma_lineage^2, sigma_study^2, sigma_eps^2)` describe statistical variance partitioning in the observational training sample, not biological heritability. Additive fixed-effect coefficients do not by themselves establish biological additivity or causal MIC fold-changes.

## 6. `mic_forensics`

**Revision 14 motivation.** Public MIC and susceptibility tables mix testing methods, assay panel limits, discordant repeated records, intermediate-call mixtures (the datasets of M in [input-arms.md](input-arms.md)), and single-study concentration of disagreements ([clindamycin-labels.md](clindamycin-labels.md)). `src/breakpoints.rs` (`grm curate --breakpoint-table`) provides strict `f64` `mg/L` interpretation without log2 rounding alongside the empirical `infer_breakpoint` path.

**Design.** `mic_forensics` is a read-only quantitative audit module that profiles MIC datasets and studies across five diagnostic views:

1. **Censoring-bound saturation:** shares of `Exact`, `AtMost`, and `Above` records overall and per study, flagging panels truncated near the clinical or empirical breakpoint.
2. **Panel-range heterogeneity:** cross-study variation in observed dilution floors and ceilings that can induce spurious study-level shifts.
3. **MIC-versus-call discordance:** pairs whose reported categorical call disagrees with `infer_breakpoint` or a caller-supplied `--breakpoint-table`, keeping ATU and unsupported combination formulations separate.
4. **Multi-record and intermediate mixing:** per-dataset counts of conflicting repeated records and intermediate-paired records without altering label consolidation.
5. **Single-study concentration:** concentration of disagreements or extreme MIC residuals within individual BioProjects/studies.

**Guards.** Strictly read-only: never modifies `curated/`, `results/`, or `report/`, and never silently drops or relabels isolates. Shareable outputs emit aggregate counts only, applying minimum-cell suppression so individual isolates cannot be reconstructed by differencing. Malformed inputs fail cleanly without tracebacks.

**What it does not claim.** Consistent with [clindamycin-labels.md](clindamycin-labels.md), a discrepancy between a reported categorical call, a quantitative MIC, and a genomic model or catalog call is a difference between two readings; forensic flags do not determine which reading is wrong, do not prove laboratory error, and do not certify filtered subsets as clinical truth.

## Revision 14 isolation guarantees and CI contracts

Every v16 implementation change must preserve the following repository-wide invariants enforced by `.github/workflows/ci.yml` ([ci.md](ci.md)):

1. **Frozen revision and schema constants.** `EVALUATION_REVISION` in `src/analysis.rs` stays `14` and `REPORT_SCHEMA` stays `2`. Existing tests in `src/analysis.rs`, `src/report.rs`, `src/baselines.rs`, `tests/selective.rs`, and `tests/learner_crosscheck/test_table.py` enforce revision `14` compatibility.
2. **Opt-in flag-off byte parity.** Every new flag or subcommand defaults to off, and new `--exp-*` flags on `grm learn` declare explicit mutual-exclusion conflicts with incompatible experiments and `--save-models` where appropriate. Unflagged `grm` invocations execute unchanged production code paths.
3. **Production learner bit-for-bit parity and machine-code layout.**
   - `bash scripts/learner-crosscheck/check_fits.sh` verifies that the learner cross-check harness writes all 17 files of `reference/learner-crosscheck/grm.sha256` byte for byte at 1 and 8 threads.
   - `bash scripts/lasso-layout/check.sh` verifies that `grm::learn::lasso::column_sum` stays an out-of-line function with zero floating-point register spills to or from the stack across the `profile`, `one-unit`, and `sixteen-units` builds ([lasso-layout.md](lasso-layout.md)).
   - `tests/hyperopt/test_protocol.py` verifies `impl Default` values in `src/learn/eval.rs`, `tree.rs`, `gbt.rs`, `scm.rs`, and `lasso.rs`.
4. **Preserved schema and planted-fault anchors.**
   - `the_committed_mic_writer_files_hold_every_key_path_the_writer_writes` (`src/analysis.rs`) and `tests/mic_aft/test_writer.py` pin exact key paths of `grm-mic-plan-result-v1` fixtures under `tests/mic_aft/writer/`.
   - `tests/c4_screen/test_faults.py`, `tests/c5_settings/test_faults.py`, and `tests/c7_outside/test_page_faults.py` require every planted-fault source snippet in `src/main.rs`, `src/input_arms.rs`, `src/input_build.rs`, `src/learn/eval.rs`, `src/learn/screen_arm.rs`, `src/learn/settings.rs`, `src/learn/inner_pick.rs`, and `src/report.rs` to occur exactly once.
   - `tests/c3_inputs/test_refused.py` pins the no-candidate refusal format string in `src/learn/eval.rs`, and `tests/dedup_portals/test_wiring.py` pins `BUCKET_BITS` and `BUCKETS` in `src/kset.rs`.
   - `tests/kcount_count.rs` and `tests/kcount_dosage.rs` check `grm --help` entries for `kcount` and its subcommands.
5. **Rust test inventory and documentation synchronization.**
   - Adding, removing, renaming, ignoring, or un-ignoring any Rust test requires regenerating `tests/rust-test-names.txt` with `bash scripts/ci/rust-test-names.sh --write` on Linux x86-64 with Rust `1.98.1`, and updating the matching named Rust test count in `README.md` (`tests/readme_summary/test_readme.py`).
   - Adding any Markdown document under `docs/` requires linking it in [INDEX.md](INDEX.md) with zero em dashes (`tests/readme_summary/test_readme.py`). Non-result architecture and contract pages belong under `Methodology, pipeline, and contracts`.
   - Every tracked file must pass `tests/public_words` (zero private paths, hostnames, box IDs, public IPv4 literals, thread links, or barred names), `tests/c3_inputs/test_m_record.py` (no table line matching the M-run tables), and `tests/readme_summary/test_readme.py` (no unpinned `README` line pointers).
6. **Release-mode overflow checks and zero warnings.** CI builds and tests with Rust `1.98.1`, `cargo fmt --check`, `cargo clippy --locked --all-targets -- -D warnings`, `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --locked`, and `CARGO_PROFILE_RELEASE_OVERFLOW_CHECKS=true cargo test --release --locked`.

## What this document does not do

It reads no sealed, held-out, outside-study, other-database, later-records, or clinical test set, and it reports no real-cohort v16 evaluation score. It changes no Revision 14 default, report, or site file, and it makes no biological or causal resistance claim from observational models.
