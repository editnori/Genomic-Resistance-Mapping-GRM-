# Four-track evaluation plan

This page is a draft plan that no lead ruling has fixed yet. It outlines four parallel evaluation tracks extending GRM beyond Revision 14 without modifying any released artifact, default pipeline behavior, or committed reference record.

Tracks A, B, and C are draft scaffolding and protocol proposals; Track D's evaluator already ships on `main` as `grm learn --exp-selective` ([selective-calling.md](selective-calling.md)). No real held-out or external cohort results have been read under these tracks, and no released default, model, or site figure changes.

## Shared Revision 14 invariants

Every track adheres to the following invariants fixed on `main`:

1. **Revision 14 immutability.** `EVALUATION_REVISION` remains `14` (`src/analysis.rs:56`) and `REPORT_SCHEMA` remains `2` (`src/analysis.rs:43`). Every Revision 14 dataset report retains `LearnerResult.conformal == []` ([equal-scoring.md](equal-scoring.md), `src/learn/eval.rs`). Pinned input files (`genomes.jsonl`, curated files, and released reports), `scripts/check-results.py`, and all committed records under `reference/` remain untouched.
2. **Sidecars and off-by-default flags.** All track machinery lives in standalone scripts, sidecar JSON/JSONL artifacts, or off-by-default experimental flags. Running `grm` without experimental flags produces byte-identical Revision 14 artifacts (once wall-clock timers are excluded, [selective-calling.md](selective-calling.md)).
3. **Retrospective scope labeling.** Every split inside a single public database (`random`, `lineage`, `study-whole`, and insertion-date or collection-year time splits) is retrospective; a page must not present an internal split as prospective or clinical validation.
4. **Output hygiene.** Summary records and comparison reports hold aggregate counts, metrics, and schema provenance only: no genome identifiers, no BioProject accessions, no per-genome rows or scores, no raw sequences, and no unapproved variant or position tokens. Track B comparison reports (`grm-rep-compare-v1`) are deterministic across Python hash seeds; `validate_report` checks each report and refuses any string key or string value holding an export sample ID substring or a `\d+\.\d+` genome-ID shape token (leaving numeric fields unread), and the test suite (`tests/point_mutations/`) runs `scripts/c7-outside/scan.py` on its own synthetic reports.
5. **Label-rule separation.** Datasets in set `M` (where intermediate or conflicting calls depend on the pending label rule) remain explicitly marked and separated from primary non-`M` readings.

## Track A: Published AMR tool benchmark harness

Track A proposes a uniform, auditable benchmark comparing published rule-based, species-specific, and trainable antimicrobial resistance tools against GRM's five built-in learners (`scm`, `cart`, `rf`, `gbt`, `lasso`) and GRM's known-gene rule (kept distinct from the standalone `amrfinderplus` program).

### Proposed benchmark tool panel (11 tools)

| Category | Tools |
|---|---|
| Published catalogue and species-specific callers (7) | `amrfinderplus`, `resfinder_pointfinder`, `card_rgi`, `staramr`, `kleborate`, `tbprofiler`, `mykrobe` |
| Trainable sequence and tabular ML baselines (4) | `kover`, `xgboost`, `lightgbm`, `elasticnet` |

### Proposed Track A rules

- **Four-tier species-drug support registry.** Before any phenotype is scored, every `(tool, species, antibiotic)` pair is assigned to one of four proposed tiers:
  - **Tier 1 (direct native support):** tool ships explicit curated or graded rules/models for that exact species and antibiotic.
  - **Tier 2 (class-level or proxy mapping):** tool emits a class-level call or a documented proxy drug call mapped by a table fixed before any run (reports must not infer mappings post hoc).
  - **Tier 3 (partial or ungraded locus support):** tool covers only a subset of target loci or reports ungraded/uncertain hits for that species-drug pair.
  - **Tier 4 (unsupported):** species or antibiotic is outside the tool's scope; scored as unsupported rather than susceptible.
- **Separate non-binary outcome accounting.** Four non-definitive outcomes are counted in separate columns on every dataset, and reports must not collapse them into susceptible (`S`) or silently drop them:
  1. `unsupported` (Tier 4 species-drug cell),
  2. `no_call` (tool ran on a supported cell but emitted no definitive call, e.g., missing target locus or low coverage),
  3. `intermediate` (`I` call emitted by the tool),
  4. `failure` (tool crash, timeout, or unparseable output).
- **Pairwise common-support and full-denominator coverage.** Every pairwise comparison between callers reports two complementary views side by side:
  - **Common-support performance:** balanced accuracy, sensitivity, specificity, VME, and ME computed on the intersection of isolates where both callers emit a definitive R/S call.
  - **Full-denominator coverage:** call rate, `unsupported`, `no_call`, `intermediate`, and `failure` shares over the full cohort denominator, accompanied by conservative sensitivity/specificity bounds counting non-calls as wrong or right.
- **Retrospective labeling of modern databases on insertion-date time splits.** When any modern reference catalogue or pretrained database is evaluated on an insertion-date or collection-year temporal split whose cutoff predates the database build, those scores are explicitly labeled **retrospective** because later isolates and resistance determinants may already have entered the modern database. Reports must not present them as prospective temporal performance.
- **Zero external-cohort winner selection.** No tool, reading mode, threshold, or hyperparameter setting is selected on any external or sealed cohort. All trainable tools tune inside outer training folds on internal retrospective splits; external cohorts are evaluated once under rules fixed before any run.

## Track B: Point-mutation representation comparison

Track B tests whether biologically structured representations of point-mutation resistance improve generalization on held-out lineages and held-out studies relative to GRM's 31-mer baseline under identical learner and tuning controls. Full draft protocol details appear in [point-mutation-plan.md](point-mutation-plan.md).

### Proposed Track B rules

- **Published-catalogue mechanism categories.** Mechanism strata (`point only`, `gene only`, `both`, `neither`) come from [mechanism-split.md](mechanism-split.md) (AMRFinderPlus core `AMR`/`POINT`/`POINT_DISRUPT` categories), and the proposed target panel is guided by the exploratory results in [mechanism-split-result.md](mechanism-split-result.md) and [lineage-curve-result.md](lineage-curve-result.md) (WHO *Mycobacterium tuberculosis* catalogue v2 graded loci). Target names, region coordinates, and variants are supplied by the caller until a run plan adds a catalogue reader.
- **Fixed splits, fixed downstream learner, and fixed tuning budget.** Every representation arm is evaluated on identical `lineage` (`grm-dataset-export-v1`) and `study-whole` (`grm-fold-file-v1`) outer folds, identical inner folds, identical cohort sample support, and the same downstream learner (`L2`-regularized class-balanced logistic regression with inner-fold regularization selection over a proposed log-spaced `lambda` grid).
- **Representation arms compared:**
  1. 31-mer baseline from `grm export` (`kmer31`),
  2. Protein-aligned known-target variants (`ProteinVariantEncoder`) with explicit `unseen_variant_count` side-feature,
  3. Gene and predefined active-site/region burden summaries (`BurdenEncoder`) across synonymous, nonsynonymous, truncating, and indel consequences,
  4. Pretrained foundation-model zero-shot scores and embeddings (`FoundationScoreAdapter`) from **ESM-2**, **Evo 2**, **ProkBERT**, and **Bacformer**,
  5. Concatenated hybrid arms combining 31-mers with structured or foundation-model representations.
- **Explicit exclusion of AlphaGenome 2.** AlphaGenome 2 is excluded for bacterial genomes. Its architecture and training corpus target mammalian eukaryotic regulatory genomics (chromatin accessibility, histone modification, transcription-factor binding, and eukaryotic splicing), which are biologically incompatible with prokaryotic operon structure, intronless coding sequences, and chromosomal point-mutation resistance mechanisms. The exposure validator (`scripts/point-mutations/exposure_audit.py`) checks names alone (`model_family`, `checkpoint_id`, `training_corpus.name`, `training_corpus.sources`, and normalized `taxonomic_scope`) and refuses manifests naming AlphaGenome or disallowed eukaryotic scopes; a run plan pins each allowed checkpoint by digest before any model runs.
- **Three-way pretraining exposure audit (`grm-rep-exposure-v1`).** Every foundation-model arm must carry a validated audit record (parsed with duplicate-key refusal) pinning checkpoint ID, checkpoint SHA-256, training corpus provenance, a calendar-valid UTC audit timestamp not after the run clock, and three independent exposure axes: `sequence_overlap_status`, `phenotype_annotation_status`, and `eval_tuning_status`. Claim ceilings derive from those three axes: `"unknown"` sequence overlap caps claims at `"retrospective_only"`, and reports must not claim `"certified_unseen_sequence"` without verified disjointness.
- **Descriptive-only DMS context.** Published deep mutational scanning (DMS) assays serve solely as descriptive biophysical context for zero-shot protein/sequence scores. Runs must not use DMS correlations to select checkpoints, filter positions, or tune thresholds on AMR evaluation cohorts.
- **Zero held-out pocket, position, or variant selection.** All target genes and active-site/region coordinates are supplied from public annotations prior to fitting. Variant vocabularies, standardization statistics, missing-value imputers, and PCA projections are fit inside each outer (and inner) training fold; mutating outer test labels or features must leave every fitted encoder state, selected hyperparameter, and model weight vector bit-for-bit identical.

## Track C: Reusable cross-database deduplication CLI and external corpus ingestion

Track C replaces ad-hoc per-experiment overlap filters (such as the one-off checks documented in [other-database-test.md](other-database-test.md)) with a reusable multi-layer deduplication CLI and provenance pipeline for external bacterial AMR corpora.

### Proposed Track C rules

- **Multi-layer cross-database deduplication.** Every candidate external isolate is checked against training and previously spent cohorts across four ordered layers:
  1. **INSDC/ENA/NCBI alias map:** resolves cross-database accession equivalences across BioSample (`SAMN`/`SAMEA`/`SAMD`), BioProject (`PRJNA`/`PRJEB`/`PRJDB`), run (`SRR`/`ERR`/`DRR`), GenBank/RefSeq assembly (`GCA`/`GCF`, exact and version-stripped), and BV-BRC genome identifiers.
  2. **Sidecar provenance JSONL:** records source database, accession aliases, collection/insertion metadata, and AST provenance in sidecar JSONL files keyed by content digest without altering `genomes.jsonl` or Revision 14 reports.
  3. **Normalized assembly and canonical k-mer set identity:** computes canonicalized contig-normalized assembly digests alongside dual canonical 31-mer set digests combining `fnv64_k31` (for compatibility with GRM's existing kset digest) and `sha256_k31` (cryptographic collision-resistant canonical 31-mer set digest).
  4. **Species-specific Mash distance thresholds:** applies proposed species-specific Mash distance cutoffs that explicitly separate biological near-relatedness (shared clonal complex, outbreak, or lineage cluster) from same-specimen / re-sequenced / re-assembled technical identity.
- **Unresolved overlaps excluded from certified external cohorts.** Isolates with missing accessions, unresolvable alias chains, or ambiguous sequence-identity status against training or spent cohorts are excluded from certified external cohorts rather than assumed disjoint.
- **Sealed records non-queryable for membership by default.** Sealed holdout cohorts are non-queryable for membership by default so iterative cohort construction cannot probe sealed contents. Before formal unsealing under an approved analysis plan, any overlap with a sealed cohort is declared `unknown`.

## Track D: Nested selective calling and abstention

Track D evaluates whether fold-safe selective calling (abstaining on uncertain or genetically distant isolates) reduces error rates among called isolates without hiding resistant cases or degrading calibration, using nested calibration outside Revision 14 reports. **`main` already ships the Track D evaluator as `grm learn --exp-selective <DIR>`** (`src/learn/selective.rs`, [selective-calling.md](selective-calling.md)) alongside `scripts/selective/summarize.py`; real release runs await a separate run plan fixed by a lead ruling.

### Track D rules (evaluator shipped on `main`)

- **Nested group-separated inner-fold calibration.** Abstention thresholds and combined uncertainty-distance rules are calibrated inside each outer training fold via group-separated inner folds (`src/learn/selective.rs`, reusing `src/learn/inner_pick.rs`: lineage-grouped inner folds on `lineage` and study-grouped inner folds on `study-whole`, keeping k-mer-identical duplicates whole). Calibration must not read outer test scores or labels.
- **Fold-safe Mash distances (`d_inner` / `d_outer`).** Nearest-training-genome Mash distances are computed within each training partition ([selective-calling.md](selective-calling.md), `src/learn/selective.rs:25-28`): inner validation isolates measure distance exclusively to their inner training partition (`d_inner`), and outer test isolates measure distance exclusively to their outer training partition (`d_outer`). No test-to-test or held-out-to-train distance leakage is permitted.
- **Primary coverage and full reporting ladder (fixed in `src/learn/selective.rs` and [selective-calling.md](selective-calling.md)).**
  - Primary target coverage: `c = 0.85` (`PRIMARY_COVERAGE = 0.85`, `src/learn/selective.rs:62`).
  - Full secondary coverage ladder: `{1.00, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50}` (`COVERAGE_LADDER`, `src/learn/selective.rs:64`).
- **Tie rule and sparse-denominator policy (fixed in `src/learn/selective.rs` and [selective-calling.md](selective-calling.md)).**
  - Ties at any selective-calling threshold are resolved by the outcome-blind tie rule `TIE_RULE` (`src/learn/selective.rs:77`; the tie rule must not consult true labels).
  - Sparse-denominator policy reports raw confusion counts on every cell and enforces a minimum called-class denominator of `25` (`SPARSE_DENOMINATOR_MIN = 25`, `src/learn/selective.rs:68`) before computing conditional error rates (called VME, called ME, called NPV); cells below the floor are flagged sparse rather than coerced to zero or silently omitted.
- **Dual operating-point reporting ([selective-calling.md](selective-calling.md)).** Every dataset reports two distinct operating views separately:
  1. **Training-calibrated operating point:** threshold chosen inside the outer training fold for target `c` and applied unchanged to the outer test fold, reporting realized coverage honestly under lineage or study shift.
  2. **Matched-coverage comparison (`floor(c * n)`):** ranks test isolates by abstention score to exact count `floor(c * n)` to isolate ranking quality across the two contrasts fixed in [selective-calling.md](selective-calling.md) and `scripts/selective/summarize.py`:
     - probability margin vs outcome-blind random thinning, and
     - margin + fold-safe Mash distance vs margin alone.
- **Asymmetric error rates among called isolates and cross-split species sign test ([selective-calling.md](selective-calling.md)).** Every operating point reports `coverage_r` (coverage among true resistant isolates), `coverage_s` (coverage among true susceptible isolates), called VME, called ME, called NPV, and full-denominator `FN / n_r` (preventing abstention from masking missed resistant isolates). Primary statistical inference uses a species-level one-sided exact binomial sign test (direction only, aggregating datasets within each species before testing across species), and a claim requires significance on **both** `lineage` and `study-whole` splits.

## Cross-track integration boundaries

| Track | Artifact / code boundary | Revision 14 reports changed? | Real scores read? |
|---|---|---|---|
| Track A | External tool adapters, 4-tier registry, common-support scorer (draft plan) | No | Not run yet |
| Track B | `scripts/point-mutations/`, `tests/point_mutations/`, `docs/point-mutation-plan.md` (draft plan) | No | Not run yet |
| Track C | Cross-database deduplication CLI and sidecar provenance JSONL (draft plan) | No | Not run yet |
| Track D | Nested selective calling evaluator shipped on `main` (`grm learn --exp-selective`, `src/learn/selective.rs`, `docs/selective-calling.md`, `scripts/selective/summarize.py`) | No (`conformal == []` unchanged) | Not run yet |
