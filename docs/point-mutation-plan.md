# Point-mutation representation comparison plan (Track B)

Not run yet. This page is a draft plan that no lead ruling has fixed yet. It proposes the protocol, exploratory-guided pilot species-drug panel, three-exposure pretraining audit rules, descriptive deep mutational scanning (DMS) boundaries, and fixed-learner comparison contract for Track B of [four-track-plan.md](four-track-plan.md).

The scaffolding lives in `scripts/point-mutations/` and synthetic unit plus leakage tests live in `tests/point_mutations/`. No Revision 14 report, `src/` file, `scripts/check-results.py` check, or committed `reference/` record is modified. Every split inside BV-BRC (`lineage`, `study-whole`, and reference `random`) is a retrospective split inside one public database; a page must not present an internal split as external or clinical validation.

## Background and terminology alignment

Track B builds on two completed Revision 14 exploratory readings and two split contracts on `main`:

- **Mechanism split ([mechanism-split.md](mechanism-split.md), [mechanism-split-result.md](mechanism-split-result.md)).** In the exploratory M1 reading ([mechanism-split-result.md](mechanism-split-result.md)), across 237 datasets in 21 species, AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) stratifies resistant genomes into `point only` (`POINT` or `POINT_DISRUPT` rows and no `AMR` row), `gene only` (`AMR` row and no point row), `both`, and `neither`. In the primary non-`M` set ([mechanism-split-result.md](mechanism-split-result.md)), 47 of 204 datasets hold 10 or more `point only` resistant genomes, and 19 datasets in 5 species hold 10 or more in both `gene only` and `point only`. In that exploratory reading on those 19 datasets (where Holm-adjusted sign tests read "no difference shown"), every learner is point ahead on the 5 quinolone datasets; on the 14 other datasets (cephalosporin, carbapenem, penicillin + inhibitor, and aminoglycoside), `scm`, `gbt`, and `lasso` are gene ahead on 14 of 14, `cart` is gene ahead on 13 and point ahead on 1, and `rf` is gene ahead on 13 and the same on 1. GRM's known-gene rule is kept separate from the AMRFinderPlus program; pages and reports must not equate GRM's known-gene rule with the AMRFinderPlus program.
- ***Mycobacterium tuberculosis* lineage curve ([lineage-curve-result.md](lineage-curve-result.md), [tbprofiler-comparison.md](tbprofiler-comparison.md)).** Across the 2,000 assemblies in the TBProfiler comparison run ([tbprofiler-comparison.md](tbprofiler-comparison.md)) and M4 lineage-curve reading ([lineage-curve-result.md](lineage-curve-result.md)) scored with TBProfiler 6.6.3 (`tbdb` commit `3ed1cb99`, WHO catalogue v2), chromosomal point mutations and coding disruptions show exploratory differences in lineage dispersion across drugs: 78 of 94 graded variants for pyrazinamide, 121 of 136 graded variants for ethionamide, and 20 of 40 graded variants for rifampin occur in only one main lineage ([lineage-curve-result.md](lineage-curve-result.md)), creating rare-variant generalization pressure under lineage holdout where exact 31-mer matching misses unseen alleles.
- **Export and split contracts ([dataset-export.md](dataset-export.md), [fold-file.md](fold-file.md), [outside-learners.md](outside-learners.md), [study-split.md](study-split.md)).**
  - `lineage` (and optional reference `random`, always labeled "training and test share lineages") reads outer folds, inner folds, sample ordering, labels, and the 31-mer binary matrix from `grm export` (`format: grm-dataset-export-v1`, `evaluation_revision: 14`, `src/analysis.rs:56`), verifying `matrix_sha256` and canonical `plan.sha256`.
  - `study-whole` reads outer BioProject-grouped folds from a reviewed `grm-fold-file-v1` file, keeping k-mer-identical duplicate groups intact and drawing deterministic group-preserving 3-fold inner partitions inside each outer training fold (`INNER_K = 3`, matching `scripts/c7-outside/outside.py:64`).

## Proposed pilot point-mutation-heavy species-drug panel

The exploratory mechanism-split result ([mechanism-split-result.md](mechanism-split-result.md)) and exploratory M4 lineage-curve result ([lineage-curve-result.md](lineage-curve-result.md)) guided this proposed pilot panel, which remains proposed until a lead ruling fixes it. The target catalogues referenced below are WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`) and AMRFinderPlus 4.2.7 (`database 2026-08-07.1`, core `POINT`/`POINT_DISRUPT` and beta-lactamase organism panels). This page names no gene, variant, marker, or residue position. In the current scaffolding, **no catalogue reader exists yet**: the caller supplies target gene names, region definitions, coordinates, and per-isolate variants in the variants manifest JSON (`--variants`) and encoder arguments (`target_genes`, `regions`, `frozen_catalogue_variants`). A dedicated public-catalogue reader with its own tests comes with the run plan. No target gene, residue coordinate, or active-site boundary is selected from held-out evaluation performance. Datasets in set `M` remain explicitly marked and separated from the primary non-`M` summary.

### Group 1: *Mycobacterium tuberculosis* chromosomal point-mutation panel (proposed)

| Dataset (antibiotic) | Label set | Planned public catalogue source (caller-supplied; no reader yet) | Exploratory dispersion profile ([lineage-curve-result.md](lineage-curve-result.md)) |
|---|---|---|---|
| `rifampin` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `rifampin` loci | Exploratory: concentrated point-mutation region; 20 of 40 graded variants in one main lineage ([lineage-curve-result.md](lineage-curve-result.md)) |
| `ethambutol` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `ethambutol` loci | Exploratory: recurrent point substitutions across lineages ([lineage-curve-result.md](lineage-curve-result.md)) |
| `pyrazinamide` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `pyrazinamide` loci | Exploratory: dispersed loss-of-function; 78 of 94 graded variants in one main lineage ([lineage-curve-result.md](lineage-curve-result.md)) |
| `streptomycin` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `streptomycin` loci | Exploratory: mixed point substitutions + coding disruption variants ([lineage-curve-result.md](lineage-curve-result.md)) |
| `levofloxacin` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `levofloxacin` loci | Exploratory: chromosomal fluoroquinolone point substitutions ([lineage-curve-result.md](lineage-curve-result.md)) |
| `moxifloxacin` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `moxifloxacin` loci | Exploratory: chromosomal fluoroquinolone point substitutions ([lineage-curve-result.md](lineage-curve-result.md)) |
| `ethionamide` | primary (`not M`) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `ethionamide` loci | Exploratory: high-diversity coding disruption; 121 of 136 graded variants in one main lineage ([lineage-curve-result.md](lineage-curve-result.md)) |
| `isoniazid` | `M` (reported apart) | WHO *M. tuberculosis* catalogue v2 (`tbdb` commit `3ed1cb99`), graded `isoniazid` loci | Exploratory: recurrent point substitutions + dispersed coding loss-of-function ([lineage-curve-result.md](lineage-curve-result.md)) |

### Group 2: Gram-negative fluoroquinolone target panel (proposed; point + acquired coexistence)

| Species | Antibiotics | Label set | Planned public catalogue source (caller-supplied; no reader yet) |
|---|---|---|---|
| *Escherichia coli* | `ciprofloxacin`, `levofloxacin`, `nalidixic acid` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` fluoroquinolone panel for *E. coli* |
| *Klebsiella pneumoniae* | `ciprofloxacin`, `levofloxacin` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` fluoroquinolone panel for *K. pneumoniae* |
| *Salmonella enterica* | `ciprofloxacin`, `nalidixic acid` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` fluoroquinolone panel for *S. enterica* |
| *Shigella sonnei* | `ciprofloxacin`, `nalidixic acid` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` fluoroquinolone panel for *S. sonnei* |
| *Pseudomonas aeruginosa* | `ciprofloxacin`, `levofloxacin` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` fluoroquinolone panel for *P. aeruginosa* |
| *Acinetobacter baumannii* | `ciprofloxacin`, `levofloxacin` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` fluoroquinolone panel for *A. baumannii* |

### Group 3: Gram-negative beta-lactam and beta-lactamase target panel (proposed)

| Species | Antibiotics | Label set | Planned public catalogue source (caller-supplied; no reader yet) |
|---|---|---|---|
| *Klebsiella pneumoniae* | `cefuroxime`, `ceftriaxone`, `ceftazidime`, `cefoxitin`, `ertapenem`, `doripenem`, `imipenem`, `ampicillin/sulbactam` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` and beta-lactamase panels for *K. pneumoniae* |
| *Escherichia coli* | `cefuroxime`, `cephalothin`, `ertapenem` | primary (`not M`) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` and beta-lactamase panels for *E. coli* |
| *Klebsiella pneumoniae* | `meropenem`, `piperacillin/tazobactam` | `M` (reported apart) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` and beta-lactamase panels for *K. pneumoniae* |
| *Escherichia coli* | `amoxicillin/clavulanate`, `ampicillin`, `meropenem` | `M` (reported apart) | AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` and beta-lactamase panels for *E. coli* |

### Group 4: Secondary point-target stress controls (proposed, exploratory beside primary panel)

- *Pseudomonas aeruginosa* `amikacin` and `tobramycin`: AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` aminoglycoside panel beside acquired resistance determinants.
- *Staphylococcus aureus* `ciprofloxacin`, `rifampin`, and `fusidic acid`: AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` panels for each listed drug.
- *Enterococcus faecium* beta-lactam and lipopeptide datasets where available in `S` or `L`: AMRFinderPlus 4.2.7 (`database 2026-08-07.1`) core `POINT`/`POINT_DISRUPT` panels for each listed drug class.

Datasets enter `lineage` when their Revision 14 export has an available lineage plan, and enter `study-whole` when they appear in the reviewed study-split set `S` ([study-split.md](study-split.md)). No dataset is dropped post hoc after reading any score.

## Representation arms and fold-leak-free extraction

All feature builders in `scripts/point-mutations/features.py` follow a `fit(train)` / `transform(eval)` separation inside every outer training fold and every inner training fold:

| Arm | Builder | Feature definition | Fold-fitted state (training fold only) |
|---|---|---|---|
| `kmer31` (baseline) | `Kmer31FoldEncoder` | `grm export` binary 31-mer presence matrix, candidate support filter `[floor, n_train - floor]` (`floor = max(3, n_used // 200)` on `study-whole`, matching `scripts/c7-outside/outside.py`, and export `min_support` on drawn splits), deduplicated training patterns, chi-square top-4,000 (`src/learn/eval.rs:111`, `scripts/c7-outside/outside.py:63`) | Candidate set, top-4,000 columns, column mean and std |
| `protein_variants` | `ProteinVariantEncoder` | Presence/absence of protein-aligned amino-acid substitutions, indels, and truncations on caller-supplied target genes, plus explicit `unseen_variant_count` side-feature counting distinct eligible variants absent from the fitted vocabulary | Sorted vocabulary (`train_only`, `catalogue_only`, or `train_union_catalogue` using caller-supplied `frozen_catalogue_variants`) |
| `gene_burden` | `BurdenEncoder` | Per-gene and per-predefined-region counts of distinct `synonymous`, `nonsynonymous`, `truncating`, and `indel` variants using caller-supplied target genes and region coordinates (no catalogue reader exists yet) | Training-fold column mean and std (zero-variance columns mapped to `0.0`) |
| `foundation_<family>` | `FoundationScoreAdapter` | Precomputed per-isolate zero-shot log-likelihood ratios (LLRs) and/or embeddings from `esm2`, `evo2`, `prokbert`, or `bacformer` aligned to `dataset.json` or `grm-fold-file-v1` row manifests | Optional train-fold mean imputer, train-fold column mean and std, optional sign-canonical SVD/PCA projection |
| `hybrid_*` | `make_concat_arm` | Column concatenation of `kmer31` with `protein_variants`, `gene_burden`, and/or `foundation_<family>` | Independent fold-safe fit of each component arm on training indices |

### Explicit model-family exclusions

- **AlphaGenome 2 (`alphagenome2`) is explicitly excluded for bacterial genomes.** AlphaGenome 2 models mammalian eukaryotic regulatory tracks (chromatin accessibility, histone states, transcription-factor binding, and eukaryotic RNA splicing). Bacterial AMR point mutations operate primarily in intronless prokaryotic coding regions and bacterial promoters/ribosomal RNAs; applying a mammalian regulatory sequence model is biologically invalid. `exposure_audit.py` reads names alone across `model_family`, `checkpoint_id`, `training_corpus.name`, and `training_corpus.sources` (refusing any mention of `alphagenome` or `alphagenome2`), and normalizes `training_corpus.taxonomic_scope` (stripping spaces, hyphens, underscores, and case) before refusing disallowed scopes (`eukaryotic_only`, `mammalian_only`, `human_only`). Because this check inspects manifest names alone rather than model weights, a run plan pins each allowed checkpoint by its SHA-256 digest before any model runs.

## Three-exposure pretraining audit protocol (`grm-rep-exposure-v1`)

Every foundation-model manifest (`grm-rep-foundation-v1`) must embed a valid `grm-rep-exposure-v1` record validated by `scripts/point-mutations/exposure_audit.py`. Audit and foundation manifest JSON files are parsed with a duplicate-key hook that refuses repeated keys in any JSON object. All audit string fields are checked against the genome-ID shape (`\d+\.\d+`) when the manifest loads, before any model fit runs, so a version with digits, a dot, and digits is refused there. Manifests missing an audit record, failing schema, shape, or timestamp validation, or exceeding their derived claim ceiling are refused before any model fit begins.

### Required fields

- `format`: `"grm-rep-exposure-v1"`
- `model_family`: one of `esm2`, `evo2`, `prokbert`, `bacformer` (exact lowercase string)
- `checkpoint_id`: pinned checkpoint identifier string (checked against excluded families; a version with digits, a dot, and digits is refused there)
- `checkpoint_sha256`: 64-character lowercase hexadecimal SHA-256 of checkpoint weights/archive
- `training_corpus`: object with `name`, `version_or_cutoff` (a version with digits, a dot, and digits is refused there), non-empty `sources` list (each checked against excluded families), and `taxonomic_scope` (normalized before checking disallowed scopes)
- `sequence_overlap_status`: `verified_disjoint` | `partial_overlap` | `confirmed_overlap` | `unknown`
- `phenotype_annotation_status`: `none_verified` | `indirect_catalogue` | `supervised_phenotype` | `unknown`
- `eval_tuning_status`: `frozen_preregistered` | `outer_train_only` | `eval_touched` | `unknown`
- `audit_evidence`: object with `method`, `checked_at_utc` (calendar-valid ISO-8601 UTC `YYYY-MM-DDTHH:MM:SSZ` not after the run's clock, or `"unverified"`, with a valid timestamp required for `verified_disjoint`), and `notes`
- `claimed_ceiling` (optional): if provided, must not exceed the automatically derived ceiling

### Automatic claim-ceiling derivation

| `eval_tuning_status` | `phenotype_annotation_status` | `sequence_overlap_status` | Derived `claim_ceiling` |
|---|---|---|---|
| `eval_touched` or `unknown` | any | any | `contaminated_exploratory` |
| `frozen_preregistered` or `outer_train_only` | `indirect_catalogue`, `supervised_phenotype`, or `unknown` | any | `non_independent_retrospective` |
| `frozen_preregistered` or `outer_train_only` | `none_verified` | `unknown`, `partial_overlap`, or `confirmed_overlap` | `retrospective_only` |
| `frozen_preregistered` or `outer_train_only` | `none_verified` | `verified_disjoint` | `certified_unseen_sequence` |

In particular, an unaudited pretraining corpus (`sequence_overlap_status = "unknown"`) always caps claims at `"retrospective_only"`, and reports must not claim `"certified_unseen_sequence"`. Concatenated hybrid arms inherit the strictest (lowest-rank) claim ceiling across their component foundation arms.

## Descriptive-only DMS alignment rules

Published deep mutational scanning (DMS) fitness datasets for antibiotic target proteins (published bacterial enzyme fitness scans aligned to catalogue target proteins) may be aligned against zero-shot foundation-model log-likelihood ratios solely as **descriptive biophysical context**:

1. **Permitted use:** reporting descriptive rank concordance (Spearman correlation) between fixed-checkpoint zero-shot variant scores and experimental fitness measurements to document whether a checkpoint captures bacterial protein biophysics.
2. **Prohibited uses:**
   - Selecting checkpoints, transformer layers, context windows, or prompt templates based on DMS scores or evaluation outcomes.
   - Deriving variant inclusion thresholds, pocket masks, or feature weights from DMS assays tuned against AMR phenotype splits.
   - Substituting DMS concordance for held-out lineage or study-split AMR evaluation.

## Fixed-learner experimental controls (`grm-rep-compare-v1`)

To attribute any performance difference to the genome representation rather than learner capacity or tuning budget, `scripts/point-mutations/compare.py` holds every non-representation factor fixed across arms:

- **Downstream learner (proposed solver settings):** deterministic class-balanced L2-regularized logistic regression solved until the gradient norm falls below `1e-9` (proposed `tol = 1e-9`, `max_iter = 60`) in pure NumPy using primal Newton-IRLS (`p <= n`) and Woodbury SPD Newton-IRLS (`p > n`).
- **Tuning budget and tie rule (proposed grid and tie rule):** identical log-spaced regularization ladder `lambda in {1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0}` (proposed 7-step grid) selected among converged grid points by lowest pooled inner-fold class-balanced log loss (inner log-loss clip `1e-9`, matching `scripts/c7-outside/outside.py:68`, rounded to 12 decimals; proposed tie rule breaking ties toward larger `lambda`). Each fold row counts the inner grid points that failed convergence (`inner_failed_grid_points`), and a fold whose inner grid points all fail convergence still keeps the lowest pooled inner balanced log loss (ties to larger `lambda`) and is counted on the fold (`inner_all_grid_failed`) and arm (`inner_all_grid_failed_folds`).
- **Null-fit parity:** any fold yielding zero features or zero gradient at initialization falls back to the outer training fold's resistant prevalence (`src/learn/mod.rs:317` `train_prevalence`, `src/analysis.rs:53-55`, [equal-scoring.md](equal-scoring.md)) and is counted in `null_fit_folds` and `constant_folds`.
- **Metrics and cutoff:** resistant call at `score >= 0.5` (`CALL_CUTOFF = 0.5`, `src/predict.rs:38`, `scripts/c7-outside/outside.py:66`), clipped log loss on `[1e-4, 1 - 1e-4]` (`LOSS_CLIP = 1e-4`, `src/cutoff.rs:32`, `scripts/c7-outside/outside.py:67`), reporting per-fold counts (`n`, `tp`, `fp`, `tn`, `fn`, `loss_sum`), pooled `balanced_accuracy`, `recall`, `specificity`, `vme`, `me`, `log_loss`, and paired arm-minus-baseline differences on identical tested support (`common_tested_n`).
- **Zero-ID report hygiene:** `grm-rep-compare-v1` enforces a key allowlist with zero per-genome predictions, zero feature/variant names, zero weights, and zero timestamps. `validate_report` checks each report by recursively walking every string key and string value in the report JSON, refusing the report whenever any string contains an export sample/genome ID anywhere as a substring or any token matching the genome-ID shape (`\d+\.\d+`), while leaving numeric values (`int`/`float`) unread so ratios holding an ID's digits are not falsely refused. The test suite (`tests/point_mutations/`) also runs `scripts/c7-outside/scan.py` on its own synthetic reports.

## Verification and leakage guards

`tests/point_mutations/` verifies all components on purely synthetic fixtures built at run time from made-up inputs (all synthetic sample IDs, locus labels, region labels, and variant tokens are built at run time from seeded generators; no real genomes, no real gene/variant/position names, no network, standard library + NumPy 1.26.4 only):

1. **Exposure audit tests (`test_exposure_audit.py`):** verifies all claim-ceiling combinations, `"unknown"` sequence overlap capping at `"retrospective_only"`, AlphaGenome refusal across `model_family`, `checkpoint_id`, `training_corpus.name`, and `training_corpus.sources`, normalized disallowed taxonomic scopes, strict calendar UTC and clock-ceiling timestamp validation, duplicate-key JSON refusal, over-claim and equal-claim boundaries, empty `sources` refusal, lower claimed ceiling reporting, and combined-arm minimum ceiling.
2. **Feature builder tests (`test_features.py`):** verifies `ProteinVariantEncoder` (including `unseen_variant_count` and support bounds), `BurdenEncoder` (gene/region boundary, deduplication, consequence buckets, population standardizer, and zero-name refusal messages), and `FoundationScoreAdapter` (strict manifest alignment including extra samples and fold-file `unused` IDs, audit gating, train-only mean imputation, scaling, and centered sign-canonical PCA).
3. **Fixed-learner comparator tests (`test_compare.py`):** verifies that both primal and Woodbury L2 logistic solvers drive the gradient norm below `1e-9` and agree numerically, checks packed `matrix.bin` single-open non-blocking read into a private read-only buffer and bit-word screening against dense screening (support bounds, exact-floor retention, deduplication, chi-square ties, chunk boundaries, full-word last bytes, highest-row retention, multi-block SHA-256 verification, non-zero padding bits, empty exports, named-pipe and `/dev/null` and short-read or extra-byte refusals, in-place write and post-load truncation isolation, atomic-rename survival, safe `close()` and post-close dataset refusal, and bounded peak resident memory), balanced weights, `0.5` cutoff, VME/delta-VME signs, study-whole floors, duplicate-group and single-class fold refusals, deterministic JSON bytes across hash seeds, string-field zero-ID refusal on all four ID-plant forms (while passing numeric ratios), and zero hits under `scripts/c7-outside/scan.py`.
4. **Leakage tests (`test_leakage.py`):** mutates every outer test label, variant list, burden count, 31-mer bit, and foundation embedding vector, and asserts that every fitted vocabulary, burden scaler, PCA projection matrix, selected inner `lambda`, and training-fold weight vector + intercept is bit-for-bit identical; refits five leaky encoders/selectors itself (full-cohort vocabulary, full-cohort burden scaling, full-cohort PCA, outer-test `lambda` selection, and outer-test refit inclusion) to confirm each leak is detected; and directly verifies that `compare.py` prevents inner null-rate leakage, outer null-rate leakage, and `unused`-row leakage into training.
5. **Documentation, wiring, and Rule 5 hygiene tests (`test_docs_and_wiring.py`):** verifies draft-plan wording, required protocol tokens, dependency bounds, CI wiring (`docs/ci.md` and `.github/workflows/ci.yml`), and broad shape-only scanning (holding no real name or half of one) across all Track B files and Track B's owned lines in `docs/ci.md`, `docs/INDEX.md`, and `.github/workflows/ci.yml`, including `_`-glued tokens and Python AST split-string folding.
