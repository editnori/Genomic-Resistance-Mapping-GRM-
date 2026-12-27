<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/wordmark-dark.svg">
  <img src="assets/wordmark-light.svg" width="322" height="80" alt="GRM, Genomic Resistance Mapping. The mark is a cube seen from one corner. Each side face is a stack of three tiles in two blues that swap from row to row, and the top face is coral.">
</picture>

GRM asks one question: can a bacterium's genome predict whether a lab reported it resistant or susceptible to an antibiotic? It learns from public BV-BRC genomes with reported lab results, one dataset per species and antibiotic, and it is scored on genomes it has not seen. Agreement with those labels does not show whether a treatment will work for a patient. The site is [genomicresistance.com](https://genomicresistance.com).

The answer so far: on the easy test, a random split, the best of 5 learners reaches a median balanced accuracy of 92.9% over 274 datasets. With whole lineages held out it reaches 87.7% over 268. Holding out whole studies, or training on earlier dates alone, also reads worse than a random split. With the best learner, 0 of 268 datasets are shown to meet both error limits, so GRM stays a research tool.

## Numbers

Each count stands alone: the tests ran on separate sets of datasets, so their counts do not add.

| Count | Number |
|---|---|
| Lab records read | 1,285,111 |
| Genomes analyzed | 23,757 of the 123,503 genomes those records name |
| Datasets, each 1 species and 1 antibiotic | 277 made and 274 scored, in 23 species |
| Models | 5 learners on all 274 datasets, and 1 known-gene rule on 253 |
| Questions with a committed answer | 46: 19 answers, 8 comparisons and 19 changes |
| Outside tools and learners compared | 7: 3 published tools and 4 other learners |
| Tools built | The pipeline (14 stages), the site and 6 standalone tools |
| Checks | 1,655 named Rust tests and 46 Python suites on every change |

## Answers

Scores are balanced accuracy, the mean of the correct-call rates on resistant and on susceptible genomes, from cross-validation on BV-BRC genomes. A lineage split holds out whole lineages, clusters of near-identical genomes. The 5 learners are SCM (a short rule set), CART (one decision tree), lasso (a sparse logistic regression), GBT (gradient-boosted trees) and RF (a random forest). VME is the share of resistant genomes called susceptible, ME the reverse. The known-gene rule calls a genome resistant from the genes a catalog lists.

The best learner of a dataset is the one with the highest random-split score. That same score is reported for it, so its random-split median is biased upward. Its lineage score is not used to choose it.

| Asked | Answer | So what | Page |
|---|---|---|---|
| How well does the best learner do on genomes whose close relatives it never saw? | Median 0.9293 on a random split (274 datasets) and 0.8768 with lineages held out (268); paired median drop 0.0377; 116 of 268 lose over 5 points | Trust the lineage figure; the random one leans on close relatives | [release-summary.md](docs/release-summary.md) |
| Which learner is best? | On unseen lineages SCM 0.8708, CART 0.8684, lasso 0.8565, GBT 0.8409, RF 0.8124 (268 datasets each); SCM's paired gap to CART (0.0026) and to lasso (0.0046) does not clear zero | SCM is not shown ahead of CART or lasso | [release-summary.md](docs/release-summary.md) |
| Does any dataset meet both research error limits? | For the best learner, 0 of 268 are shown to meet VME ≤1.5% and ME ≤3% by 95% intervals (239 shown to miss, 29 undecided) | Research use only; 14 of 268 meet FDA 2009 guidance wording, which is no regulatory test | [release-summary.md](docs/release-summary.md) |
| Does learning beat the known-gene rule? | Rule ahead or within 2 points on 108 of 249 datasets (74 of 80 where it scores ≥0.85); best learner ahead by over 2 points on 141 of 249 | Each wins somewhere | [release-summary.md](docs/release-summary.md) |
| Do other input settings help, in 4 species? | No single change is shown better than the default across 49 answered datasets (cap-4000 better 31 of 49; cap-1000 worse 25 of 33; budget-1000 worse 37 of 49) | The release keeps its settings | [input-comparison-runner.md](docs/input-comparison-runner.md) |
| Where a learner misses and AMRFinderPlus does not, why? | No single 31-mer row follows the program's call on the training genomes for 107 of 177 miss pairs | Other inputs were tested first | [refit-result.md](docs/refit-result.md) |
| Does a learner choose the same features from fold to fold? | Across lineage folds a learner's chosen features overlap by a median of 0.050 to 0.183 on 233 of 238 datasets | A model's features are not markers | [refit-result.md](docs/refit-result.md) |
| Do the 5 learners miss the same genomes? | On the lineage split all 5 miss 6,316 of 93,786 resistant genomes on 268 datasets, where independent misses would give 657 | No swap among the 5 learners recovers these genomes | [learner-overlap-result.md](docs/learner-overlap-result.md) |
| Is there signal beyond lineage and study? | Weighting species, datasets and groups equally, the learners' mean ranks the resistant genome first 75.1% of the time in 2,783 matched groups (283,118 pairs), ties counting half | Signal remains inside matched groups | [matched-accuracy.md](docs/matched-accuracy.md) |
| Do learners find resistance from acquired genes and from point changes alike? | Across 19 datasets, each learner's recall is higher on gene-only genomes on 13 or 14 and on point-only genomes on 5 or 6; the plan's test shows no difference | A lean to acquired genes that the plan's test does not show | [mechanism-split-result.md](docs/mechanism-split-result.md) |
| Does the mix of resistance calls move between collection years? | From 2010 to 2014 against 2015 to 2019, 110 of 285 species and drug class cells can be read, all in 6 of 21 species, and 0 move | No move shown | [mechanism-split-result.md](docs/mechanism-split-result.md) |
| Do learners find the resistance the known-gene rule does not call? | On the lineage split their mean vote calls 41,800 of 47,364 resistant genomes the rule calls and 11,989 of 15,514 it does not call | Learning finds much of what the rule does not call | [mechanism-year-result.md](docs/mechanism-year-result.md) |
| How fast do *M. tuberculosis* lineages fill the catalogue? | Over 20 reports, 18 antibiotics have a graded variant; ethionamide has the most, 136, and 121 of them sit in 1 main lineage only | The count describes the deposits of one public database | [lineage-curve-result.md](docs/lineage-curve-result.md) |
| Does the *M. tuberculosis* catalogue's size track the resistant share or the count of resistant genomes? | Over 16 antibiotics the rank correlations are 0.522 and 0.470 | These numbers cannot tell the two apart | [catalogue-size-result.md](docs/catalogue-size-result.md) |
| Do clindamycin labels lean on single studies? | In each of the 6 clindamycin datasets 1 study holds most or a large share of the known-gene rule's disagreements with the reported label; 5 of 6 get a caveat | Read those 5 figures with their caveat | [clindamycin-labels.md](docs/clindamycin-labels.md) |
| Does the MIC model beat the training median on new lineages? | Better on 47 of 100 datasets, the same on 19 and worse on 34, with no interval above zero | Not shown better; the maintainer rules what the site says | [mic-comparison.md](docs/mic-comparison.md) |
| How much does the tree learners' tie rule move the figures? | On the 169 of 274 datasets run, a metric changes for CART on 61, RF on 166 and GBT on 149 | A sensitivity, not a gain; the release keeps its rule | [tie-rule.md](docs/tie-rule.md) |
| Do tuned learner settings beat the fixed defaults? | On 200 synthetic cohorts the tuning rule lost 0.0126 against the default for SCM on the lineage split (95% interval 0.0088 to 0.0163) | The release keeps its fixed defaults; the rule stayed within 0.005 in the other nine cells | [hyperopt-selection.md](docs/hyperopt-selection.md) |
| Does the lasso converge on the datasets of its large-species scan? | 18 of 18 pass the scan's convergence test, and the release's lasso figures are reproduced bit for bit on 18 of 18 | Reproduced on these datasets; this says nothing about accuracy | [lasso-stopping.md](docs/lasso-stopping.md) |

The VME ≤1.5% and ME ≤3% limits are an adapted research screen. They are not an applicable FDA criterion, and meeting them does not make a learner fit for clinical use. Every figure is retrospective. No external or clinical validation has been done.

## Compared

GRM set beside published tools, other learners, other data and other splits.

| Compared with | Kind | Version | Datasets | Result | So what | Page |
|---|---|---|---|---|---|---|
| Kover | Published tool | 2.0.7 | 12, the smallest eligible of each of 12 species | Kover minus GRM's SCM balanced accuracy is -0.0516: lower on 8 of 12, higher on 2 | GRM's SCM scores higher on most; not shown to carry to larger datasets | [kover-comparison.md](docs/kover-comparison.md) |
| AMRFinderPlus | Published tool | 4.2.7 | 235 in 21 species | The full program is ahead of GRM's known-gene rule on 94 of 235, level on 102 and behind on 39; SCM minus program has a median of +0.0048 (95% species interval -0.0063 to +0.0466) | The program is ahead of the rule more often than behind; SCM is not shown apart from it | [amrfinderplus-comparison.md](docs/amrfinderplus-comparison.md) |
| TBProfiler | Published tool | 6.6.3 | 14 graded *M. tuberculosis* drugs | TBProfiler scores higher than SCM on 8 of 14, CART on 9, lasso on 10, GBT on 10 and RF on 13 (SCM minus TBProfiler median -0.0058) | The tool leads each learner on more drugs than it trails; SCM is closest | [tbprofiler-comparison.md](docs/tbprofiler-comparison.md) |
| A dense neural network | Other learner | 1 setting | 24 in 12 species | Median -0.0593 lineage balanced accuracy against the best of 5 learners picked in hindsight per dataset, which favours the 5; higher on 1 of 24 | No gain shown, and none ruled out | [dense-network.md](docs/dense-network.md) |
| Newly deposited BV-BRC studies | Other data | Revision 12 models | 7,258 genomes | The lineage figure holds on 32 of 81 datasets for SCM, 23 of 81 for CART and 7 of 25 for lasso | New studies score below the lineage figure on most datasets | [outside-study-results.md](docs/outside-study-results.md), [by species](docs/outside-study-results-by-species.md) |
| NCBI | Other data | Revision 14 models | 13,377 genomes in 9 species | SCM meets the plan's rule in 6 of 8 species (52 of 84 datasets), CART in 5 of 8 | Holds in most species, not all | [other-database-test.md](docs/other-database-test.md) |
| Study | Other split | BioProjects held whole | 70 in 9 species | Worse than random folds for 5 of 5 learners on log loss and specificity | Random folds flatter: a held-out study reads worse | [study-split.md](docs/study-split.md) |
| Date | Other split | Earlier public dates train | 24 in 4 species | Worse than a size-matched random draw for 5 of 5 learners on log loss and balanced accuracy | The same for later genomes | [time-split.md](docs/time-split.md) |

## Changes

A learner carries a change when it meets conditions 1 and 2: its lineage gain's interval lies above zero and a sign test favours it. Conditions 3 to 5 check a twin run, recall and the study split; a change meeting conditions 1 to 5 goes to the maintainer. A learner meets the release row when its error and coverage at a smaller class stay within margins of those at 25. "No difference shown" keeps the release's setting; it does not mean equal. Stage 3 has its own four conditions.

| Change | Datasets | Species | Result by the plan's rule | The release keeps | Page |
|---|---|---|---|---|---|
| 10 genomes a class, not 25 | 89 | 10 | 0 of 5 learners meet the release row: not a candidate | 25 genomes a class | [cohort-result.md](docs/cohort-result.md) |
| 15 genomes a class, not 25 | 89 | 10 | 0 of 5 learners meet the release row: not a candidate | 25 genomes a class | [cohort-result.md](docs/cohort-result.md) |
| 20 genomes a class, not 25 | 89 | 10 | 1 of 5 learners meet the release row: not a candidate | 25 genomes a class | [cohort-result.md](docs/cohort-result.md) |
| The top 4,096 genomes a species, not 2,000 | 143 | 8 | 0 of 5 learners carry it: does not pass | 2,000 genomes a species | [cap-arms-result.md](docs/cap-arms-result.md) |
| Unitigs, as the input | 233 | 23 | 0 of 5 learners carry it: does not pass | 31-mer presence | [input-arms-result.md](docs/input-arms-result.md) |
| K31 plus k-mer counts, as the input | 233 | 23 | 0 of 5 learners carry it: does not pass | 31-mer presence | [input-arms-result.md](docs/input-arms-result.md) |
| K31 plus amino-acid k-mers, as the input | 233 | 23 | 2 of 5 learners carry it: does not pass | 31-mer presence | [input-arms-result.md](docs/input-arms-result.md) |
| The AMRFinderPlus program's calls alone, as the input | 204 | 21 | Carried by 4 of 5 learners on 203 of 204 datasets: passes conditions 1 to 5; the maintainer rules next | 31-mer presence, until the maintainer rules | [input-arms-result.md](docs/input-arms-result.md), [datasets of M](docs/input-arms-m-count.md), [datasets left out](docs/input-arms-m-left-out.md) |
| K31 plus the AMRFinderPlus program's calls, as the input | 204 | 21 | 0 of 5 learners carry it: does not pass | 31-mer presence | [input-arms-result.md](docs/input-arms-result.md) |
| A screen within lineages, keeping the top 4,000 | 233 | 23 | Meets conditions 3 to 5, not 1 and 2: does not pass | Its screen and budget | [screen-arms-result.md](docs/screen-arms-result.md) |
| A screen within lineages, keeping the top 16,000 | 233 | 23 | Meets conditions 3 to 5, not 1 and 2: does not pass | Its screen and budget | [screen-arms-result.md](docs/screen-arms-result.md) |
| A candidate floor fixed at 3 | 92 | 11 | 0 of 5 learners carry it: does not pass | Its floor | [screen-arms-result.md](docs/screen-arms-result.md) |
| Each learner's settings searched inside each training fold | 55 | 8 | 0 of 5 learners carry it: does not pass | Its fixed settings | [settings-arms-result.md](docs/settings-arms-result.md) |
| A call cutoff chosen inside each training fold | 55 | 8 | 0 of 5 learners carry it: does not pass | Its cutoff | [settings-arms-result.md](docs/settings-arms-result.md) |
| A learner picked inside each training fold | 233 | 23 | Better on 37 of 232, worse on 39: no difference shown | Its pick | [served-pick-result.md](docs/served-pick-result.md) |
| Outside learner: XGBoost 3.0.5, in place of GRM's boosted trees | 233 | 23 | Better on 58 of 232 datasets and worse on 17, median difference 0.003; meets conditions 1 to 4, not 5: does not pass | GRM's boosted trees | [outside-learners-result.md](docs/outside-learners-result.md) |
| Outside learner: LightGBM 4.6.0, in place of GRM's boosted trees | 233 | 23 | Better on 62 of 232 datasets and worse on 14, median difference 0.003; passes conditions 1 to 5; the maintainer rules next | GRM's boosted trees, until the maintainer rules | [outside-learners-result.md](docs/outside-learners-result.md) |
| Outside learner: an elastic net, scikit-learn 1.7.2, in place of GRM's lasso | 233 | 23 | Better on 71 of 232 datasets and worse on 19, median difference 0.006; passes conditions 1 to 5; the maintainer rules next | GRM's lasso, until the maintainer rules | [outside-learners-result.md](docs/outside-learners-result.md) |
| Stage 3 added to the revision 15 candidate | 242 | 21 | Datasets finding fewer resistant observations than the release's best learner rise from 16 to 45: does not pass | The revision 15 candidate without stage 3 | [stage3-result.md](docs/stage3-result.md) |

## Lessons

1. The easy test flatters: 92.9% on a random split falls to 87.7% on unseen lineages; holding out whole studies, or training on earlier dates alone, also reads worse than a random split.
2. The top learners score alike: SCM is not shown ahead of CART or lasso, and 2 of 3 outside learners meet conditions 1 to 5 and wait for the maintainer.
3. Misses are shared: all 5 learners miss the same 6,316 resistant genomes, and in each of the 6 clindamycin datasets 1 study holds most or a large share of the known-gene rule's disagreements with the reported label.
4. The input matters: of the changes to GRM's own settings, only one met conditions 1 to 5, the AMRFinderPlus program's calls as the input.
5. Known genes and learning each win somewhere, so neither replaces the other.
6. For the best learner, 0 of 268 datasets are shown to meet both research error limits. This screen does not validate use in a clinical lab.

## Tools

| Tool | Job | Size | Page |
|---|---|---|---|
| Pipeline, `grm` | Downloads the lab records and genomes, builds the datasets, scores the learners and writes the reports | 14 stages | [Stages](#stages) |
| Site | Shows each report: scores, gene and panel evidence, and MIC predictions | 1 site | [genomicresistance.com](https://genomicresistance.com) |
| Standalone tools | Run on their own inputs, apart from the pipeline | 6 tools | [Standalone tools](#standalone-tools) |

## Open

| Plan | Status | Page |
|---|---|---|
| Mixing the learners' scores into one | Plan, gates and planted faults committed; not read yet | [combiner-result.md](docs/combiner-result.md) |
| Split by time, staggered | Plan frozen; not run yet | [time-split-stagger.md](docs/time-split-stagger.md) |
| Later lab records | Records set aside and counted with no fit; the test has not run | [assumption-plan-later-records.md](docs/assumption-plan-later-records.md) |
| Published tools through one harness | Harness built; no tool run through it yet | [benchmark-harness.md](docs/benchmark-harness.md) |
| Four tracks after revision fourteen | Draft, not fixed by a lead ruling; not run yet | [four-track-plan.md](docs/four-track-plan.md) |
| Point changes as input | Draft, not fixed by a lead ruling; not run yet | [point-mutation-plan.md](docs/point-mutation-plan.md) |
| Association analysis | Planned; not run | [association-plan.md](docs/association-plan.md) |
| The maintainer's rulings | The AMRFinderPlus program's calls as input, and LightGBM and the elastic net as learners, wait for the maintainer's ruling | [assumption-plan.md](docs/assumption-plan.md) |
| No-genome baselines | Tool built; no result page reads it yet | [baselines.md](docs/baselines.md) |
| MIC survival-model protocol | Standalone checks and contrasts built; no result page yet | [mic-aft-protocol.md](docs/mic-aft-protocol.md) |
| Selective calling and abstention | Experimental, off by default; no result page yet | [selective-calling.md](docs/selective-calling.md) |
| Null-fold refit | Experimental, off by default; no result page yet | [null-fold-refit.md](docs/null-fold-refit.md) |

## Use

- **Read the results.** Open [genomicresistance.com](https://genomicresistance.com), download the reports from the [`data-rev14-274-20261112` release](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/releases/tag/data-rev14-274-20261112), or browse [docs/INDEX.md](docs/INDEX.md).
- **Run it.** [Setup](#setup) builds the pipeline and the dashboard. [Run](#run) scores one species and serves the result on your machine.
- **Check a number.** [Checks](#checks) recomputes each learner's counts and balanced accuracy from the saved scores, apart from the code that wrote them.
- **Use a tool alone.** [Standalone tools](#standalone-tools) lists the tools that run on their own inputs, apart from the pipeline.
- **Reuse the name.** `assets/` holds the name beside the mark, for light and dark pages. The mark alone is `web/public/favicon.svg`.


## Flow

| Step | Reads | Writes |
|---|---|---|
| Collect | BV-BRC | lab records, genome metadata, assemblies, and the AMRFinderPlus reference gene catalog |
| Curate | the lab records and genome metadata | one dataset per species and antibiotic where each class has enough genomes with a reported call |
| Describe | each genome's assembly | its 31-base DNA substrings (k-mers), its lineage, and one feature matrix per species |
| Evaluate | the matrix and the reported calls | scores for five learners and GRM's known-gene rule, on a random split and on a lineage split |
| Report | the saved scores | one report per dataset, and the index the dashboard reads |

[Stages](#stages) gives each step's command and output path.
## Status

The site serves evaluation revision 14. Of its 277 curated datasets, 274 have a report and 3 have none, because one class is under the minimum of 25 genomes. The 274 reports cover 23 species. The three without a report are *Escherichia coli* amoxicillin, *Klebsiella pneumoniae* cefotaxime, and *Staphylococcus aureus* methicillin. The published report lists them in `SKIPS.json`.

Every figure is internal validation: cross-validation on public BV-BRC genomes, scored against their reported calls. No external, prospective, or clinical validation has been done. [docs/outside-study-results.md](docs/outside-study-results.md) and [docs/study-split.md](docs/study-split.md) add retrospective tests across studies inside BV-BRC, and [docs/other-database-test.md](docs/other-database-test.md) adds a test on data from another public database. None of these is external validation.

Read each learner's figures with their split and their evaluation revision. The lineage split holds out whole lineages, and a report records why when that split could not be formed. From revision 14 every learner's figures cover every isolate of the split ([docs/equal-scoring.md](docs/equal-scoring.md)).

Each released clindamycin figure carries a kind of caveat, which [docs/clindamycin-labels.md](docs/clindamycin-labels.md) gives.

For the full revision 5 to 14 change history, retired Vast host notes, and revision-5 `research.json` packaging details, see [docs/revision-history.md](docs/revision-history.md). Revision 14 was run for the same 274 datasets on 12 November 2026, from revision 12's inputs. Of the 274 reports, 162 differ from revision 12 only in the revision number and the run time, 39 in panel rows only, 48 only in the rows of a learner with a null fit, and 25 in both. The best learner changed in 21 datasets.

## Givens

[Givens](https://github.com/editnori/givens) is a provisional shared browser of the definitions and assumptions that four projects use: GRM, SigDrug, KSD and CondEvent. Its repository is private for now. GRM's entries there cover evaluation terms only: dataset, split, evaluation revision, report figure, and how a figure reads on newly deposited genomes. They hold no sequence or gene content.

GRM writes its entries to `reference/givens-export/grm.json` with `scripts/givens-export/export.py` ([docs/givens-export.md](docs/givens-export.md)). Each count there is read from a committed summary file or quoted from a document of this repository, and an entry GRM has not counted says so. The same script writes [docs/givens-terms.md](docs/givens-terms.md), a page of those terms and counts to read. Givens keeps a copy of this file under the GRM commit it took it from, beside the file's sha256. GRM reads nothing from Givens when it runs.

## Setup

Use Linux or WSL with Rust 1.89 or newer, Node.js 22 and npm, and Bash, `flock`, and `nice` for the pipeline launcher. Python 3 is needed only for the report checks.

`.cargo/config.toml` sets `target-cpu=x86-64-v3`, so the learners' bit counting uses the CPU's popcount instruction and the binary runs on any x86-64 CPU with AVX2 (Intel Haswell, AMD Zen and newer). For a long run on the machine that builds it, `RUSTFLAGS="-C target-cpu=native" cargo build --release --locked` builds for that CPU instead; that binary may not start on another CPU. The release profile in `Cargo.toml` splits the crate into 4 codegen units. The lasso keeps its speed under any split, and [docs/lasso-layout.md](docs/lasso-layout.md) gives the reason and the command that checks it.

```bash
cargo build --release --locked
npm --prefix web ci
npm --prefix web run build
```

Download the BV-BRC antimicrobial resistance (AMR) records, the genome metadata, and the AMRFinderPlus reference gene catalog, then curate the datasets:

```bash
./target/release/grm fetch amr
./target/release/grm fetch genomes
./target/release/grm fetch catalog
./target/release/grm curate --cap 2000 --min-class 25
```

`grm count` and the pipeline stop when the catalog does not load, because counting records each genome's catalog gene calls. `--allow-missing-catalog` counts anyway, which leaves reports without the catalog baseline and gene panel detections.

Antibiotic names resolve through GRM's bundled vocabulary. To add a SigDrug checkout's reviewed vocabulary, pass `--sigdrug-vocabulary /path/to/sigdrug/data/drug/compendium/facts/vocabulary` to `curate` or set `GRM_SIGDRUG_VOCABULARY`; the report records which vocabulary was used.

Git ignores `data/` (downloads, results, and reports), `target/`, `web/dist/`, and `node_modules/`.

## Run

Run one species, then serve the dashboard:

```bash
bash scripts/run-pipeline.sh --species klebsiella_pneumoniae
./target/release/grm serve --port 8641
```

Open <http://127.0.0.1:8641>. `grm serve` listens only on 127.0.0.1 and serves the app in `web/dist` with the report in `data/report`. For frontend work, `npm --prefix web run dev` starts the Vite dev server, which maps `/data` to the same `data/report`; `GRM_REPORT_DIR=<root>/report` points it at a report built with `--data <root>`.

`scripts/run-pipeline.sh` runs `grm pipeline` one species at a time: it downloads the selected assemblies, counts, builds structure and matrix, learns, and rebuilds the dashboard report, so finished species appear while the rest run. It runs at `nice -n 10` with 64 Rayon threads; set `RAYON_NUM_THREADS` to fit the host. It raises the open-file limit to 8192 because `grm matrix` opens every genome's kset (its k-mer file) at once and can stop with "Too many open files" at a lower limit. It passes `--drop-ksets`, which deletes a species' ksets after its learning succeeds and keeps the matrix and results. It also locks `data/logs/pipeline.lock`, so a second launcher exits.

For a detached run:

```bash
mkdir -p data/logs
nohup setsid bash scripts/run-pipeline.sh \
  --species klebsiella_pneumoniae,staphylococcus_aureus \
  >data/logs/pipeline.log 2>&1 </dev/null &
tail -f data/logs/pipeline.log
```

The launcher writes its PID to `data/logs/pipeline.pid` and, on exit, its exit code to `data/logs/pipeline.exit`. A launcher killed by SIGKILL writes no exit file and leaves its PID file behind, so check that PID and the log as well.

## Deploy

A Cloudflare Worker serves genomicresistance.com from one R2 bucket, with no origin process. [docs/static-hosting.md](docs/static-hosting.md) covers the bucket, the release scripts and their checks. On 13 November 2026 the site answered HTTP 200 with the revision-14 report, 274 datasets over 23 species.

The earlier host-based `grm serve` + Cloudflare Tunnel toolkit stays in `scripts/deployment/` ([docs/deployment.md](docs/deployment.md), [docs/revision-history.md](docs/revision-history.md)).

## Stages

Every command takes `--data <directory>` (default `data`), and the output paths are relative to it:

| Stage | Command | Output |
|---|---|---|
| Download | `grm fetch amr`, `genomes`, `catalog`, `fasta` | `bvbrc/`, `catalog/`, `fasta/` |
| Curate | `grm curate` | `curated/`, `species/<slug>/genomes.txt` |
| Count | `grm count --species <slug>` | `species/<slug>/counted.json`, `species/<slug>/ksets/` |
| Structure | `grm structure --species <slug>` | `species/<slug>/structure.json` |
| Features | `grm matrix --species <slug>` | `species/<slug>/matrix/` |
| Evaluate | `grm learn --species <slug>` | `species/<slug>/results/<id>.json` |
| Evaluate on supplied folds | `grm learn --species <slug> --fold-file <file> --fold-out <dir>` | `<dir>/<dataset>.<scheme>.json` ([docs/fold-file.md](docs/fold-file.md)) |
| Report | `grm report` | `report/` |
| Research | `grm research --revision5-reports <dir> --out <file>` | the `--out` file ([docs/revision-history.md](docs/revision-history.md)) |
| Intervals | `grm intervals` | `report/intervals/<id>.json` ([docs/operations-reference.md](docs/operations-reference.md)) |
| Baselines | `grm baselines` | `report/baselines/<id>.json`, `report/baselines.json` ([docs/baselines.md](docs/baselines.md)) |
| Provenance | `grm fetch genome-dates`, then `grm provenance` | `bvbrc/genome_dates.jsonl` and its manifest, `report/provenance/<id>.json` ([docs/provenance-fields.md](docs/provenance-fields.md)) |
| Predict | `grm predict --report <file> --fasta <files>` | JSON lines on standard output, or `--out` ([docs/prediction-contract.md](docs/prediction-contract.md)) |
| Export | `grm export --species <slug> --out <dir>` | `<dir>/<id>/matrix.bin` and `dataset.json`, for a learner outside GRM ([docs/dataset-export.md](docs/dataset-export.md)) |

`--species` takes comma-separated slugs; `grm pipeline` and `grm fetch fasta` use every curated species without it. `grm learn --species <slug> --only meropenem` learns one antibiotic (`--only` also takes dataset ids), and `--force` recomputes reports even when their inputs have not changed.

To run one species by hand, raise the open-file limit first, as the launcher does:

```bash
ulimit -n 8192
./target/release/grm fetch fasta --species klebsiella_pneumoniae
./target/release/grm count --species klebsiella_pneumoniae
./target/release/grm structure --species klebsiella_pneumoniae
./target/release/grm matrix --species klebsiella_pneumoniae
./target/release/grm learn --species klebsiella_pneumoniae
./target/release/grm report
```

`grm fetch fasta` downloads only missing assemblies. `grm report` publishes saved results without recomputing them. Each build removes the report files it did not publish, so builds take turns through a lock on `data/report`, and a `grm report` started during another build waits for it to finish.

## Standalone tools

These tools run from one command on their own inputs, need no release report, and each has a suite in the hosted CI checks ([docs/ci.md](docs/ci.md)). They are separate from the stages above. `grm predict` and `grm export` are not listed, because both read a release's own outputs.

| Tool | What it does | Command | CI suite |
|---|---|---|---|
| Benchmark harness | Scores calls from published AMR tools against GRM's learners on the same isolates, splits, and rules. It has adapters for Kover, AMRFinderPlus, and TBProfiler, among others, and no tool has been run through it yet ([docs/benchmark-harness.md](docs/benchmark-harness.md)) | `python3 -s -B -m scripts.bench.run_lambda --tool xgboost --out <dir> --split-scheme lineage --time-provenance retrospective_same_db --known-ids <ids> --offline --dry-run` | `tests/bench` |
| Point-mutation comparison | Compares ways to represent point mutations for one fixed learner on one exported dataset. The plan is a draft and has not been run ([docs/point-mutation-plan.md](docs/point-mutation-plan.md)) | `python3 -I scripts/point-mutations/compare.py run --export <dir> --scheme lineage --seed <seed> --out <file>` | `tests/point_mutations` |
| Deduplication | Builds a reference index from genome metadata, then screens a query batch against it for exact and near duplicates ([docs/dedup-tool.md](docs/dedup-tool.md)) | `grm dedup index --metadata <genomes.jsonl> --out <index>`, then `grm dedup screen --reference <index> --query <queries.jsonl> --out <dir>` | `tests/dedup_portals` and `cargo test` |
| Selective-calling summary | Reads the files `grm learn --exp-selective` writes and tests, species by species, whether abstaining cuts very major errors ([docs/selective-calling.md](docs/selective-calling.md)) | `python3 -I scripts/selective/summarize.py <selective_dir> --out <summary_dir>` | `tests/selective` |
| K-mer counter | Counts canonical k-mers in FASTA or FASTQ files within a memory budget and writes a verified table ([docs/kcount-counter.md](docs/kcount-counter.md)) | `grm kcount count --input <reads.fa> --k <k> --out <table.ktab>` | `cargo test` (`tests/kcount_*.rs`) |
| K-mer counter benchmark | Generates a synthetic cohort and times k-mer counting and matrix tools on it. It has no page of its own | `python3 -I scripts/kmer-bench/cli.py generate --out <cohort>`, then `python3 -I scripts/kmer-bench/cli.py run --cohort-dir <cohort> --out-dir <out> --dry-run` | `tests/kmer_bench` |

**Reporting review.** Run `python3 -I scripts/reporting-review/report.py` to see how many Revision 14 reports met both research limits by point estimate and how many met, missed or remained undecided under the interval check. The [reporting review guide](docs/reporting-review.md) shows how to check an anonymous table of repeat counts and save the report as JSON or HTML.

## Evaluation

A dataset is one species and one antibiotic. `grm curate` admits it when the resistant and the susceptible class each reach `--min-class` genomes, counting only reported calls and leaving out genomes reported as both R and S for that drug. Labels inferred from an MIC, using the MIC cutoff that best reproduces the reported calls, stay in the curated phenotypes, marked `label_from_mic`, and no learner trains or is scored on them. Curation records each dataset's class minimum and selects at most `--cap` genomes per species, favoring genomes with more reported calls and with calls in each drug's rarer class. Learning applies the class minimum again among the downloaded genomes, and a dataset that falls short there logs `<id>: too few labeled genomes after download, skipped` and gets no report, so a species can publish fewer reports than it has curated datasets.

Counting writes each genome's canonical k-mers, where a sequence and its reverse complement count once, to a sorted, bucketed kset. The matrix keeps k-mers present in at least two genomes and absent from at least two, and merges k-mers present in exactly the same genomes into one pattern, the yes/no feature the learners use. Feature cards link each pattern to the genomes that carry it and to its gene and product in a reference genome.

The five learners are a Set Covering Machine (a few presence or absence rules joined by AND or OR, the model Kover uses), CART (a single decision tree), a random forest, gradient-boosted trees, and lasso logistic regression. The catalog baseline finds AMRFinderPlus reference genes with GRM's own k-mer matching, in place of the AMRFinderPlus program, and applies GRM's drug rules to the hits.

Each learner is cross-validated on two splits. The random split is stratified 5-fold cross-validation, the scheme most published numbers use, with each fold keeping the dataset's R/S mix. The lineage split holds out whole lineage clusters, so a test genome has no near-identical relative in training, and the gap between the two splits shows how much a score depends on such relatives. The lineage split is unavailable when whole lineages cannot fill outer and inner folds that each hold both classes, and the report records why.

Tuning and feature screening use only each outer fold's training genomes. From evaluation revision 7, the random forest is screened too, each fold's random draws are seeded from the fold so any held-out fit can be rebuilt, and the forest's subsamples and node features come from separate random streams. A boosted model with no trees or a lasso with no weights is a null fit: it has learned nothing beyond the class balance. From evaluation revision 14 it scores each isolate of its test fold at the share of resistant genomes in that fold's training set, called resistant at 0.5 or more, so every learner's metrics cover every isolate; revisions 7 to 13 made no call for those isolates and scored only the rest ([docs/equal-scoring.md](docs/equal-scoring.md)). The headline learner has the best random-split balanced accuracy (the mean of sensitivity and specificity) among learners scored on every isolate on every split that ran, so a learner missing from a lineage split that ran cannot be the headline. Saved predictions keep the 64-bit precision the metrics used.

A report also keeps what each outer fold's model reads (`fold_models`), so agreement between folds and with the final models can be counted, and for each genome the catalog groups whose own hit counts for the drug's rule (`rule_groups`). Both are optional additions that change no score, the reports of the revision 14 release do not have them, and a report gains them when it is next computed ([docs/report-rule-fields.md](docs/report-rule-fields.md)).

MIC regression predicts each isolate's MIC and is scored separately, by agreement within one doubling dilution. The catalog baseline and the simulated molecular panels describe which target genes or wild-type regions each assembled genome carries and how often that agrees with the lab call in this cohort.

## Reuse and derived outputs

Pipeline reuse checks, input fingerprints, `--drop-ksets`, `grm learn --force`, `grm curate` reruns, and full details of `grm intervals`, `grm baselines`, and `grm provenance` live in [docs/operations-reference.md](docs/operations-reference.md).

- **Intervals (`grm intervals`):** Writes `report/intervals/<id>.json` for every dataset `report/index.json` lists: for each learner row of each split, a two-sided 95% Clopper-Pearson (exact binomial) interval for VME, over the resistant isolates the row called (`fn` of `tp + fn`), and for ME, over the susceptible ones (`fp` of `tn + fp`). See [docs/operations-reference.md](docs/operations-reference.md#intervals) for zero-denominator handling, count pins, and SciPy `beta.ppf` reference checks.
- **Baselines (`grm baselines`):** Writes `report/baselines/<id>.json` and `report/baselines.json` with the constant training-fold MIC and lineage-identity baselines ([docs/baselines.md](docs/baselines.md), [docs/operations-reference.md](docs/operations-reference.md#baselines)).
- **Provenance (`grm fetch genome-dates`, `grm provenance`):** Writes `report/provenance/<id>.json` with source-proxy dates and record metadata, pinned to report and input SHA-256s ([docs/provenance-fields.md](docs/provenance-fields.md)); not part of public site releases yet.

## Checks

`.github/workflows/ci.yml` runs the Rust, Python, deployment-toolkit and web checks on every push and pull request. [docs/ci.md](docs/ci.md) lists its jobs and what it leaves out, such as the web app's browser check.

```bash
cargo test --locked
cargo fmt --check
npm --prefix web test
npm --prefix web run typecheck
npm --prefix web run build
printf '%s\n' scripts/run-pipeline.sh scripts/deployment/*.sh scripts/deployment/tests/*.sh | xargs -n1 bash -n
bash scripts/deployment/tests/dry-run.sh
bash scripts/deployment/tests/apply.sh
```

`scripts/check-results.py` and `scripts/metric-audit/` check saved reports apart from the Rust code that wrote them. Build `foldgen` and run their tests:

```bash
cargo build --release --locked --manifest-path scripts/metric-audit/foldgen/Cargo.toml
python3 -I scripts/metric-audit/tests/test_check_results.py
python3 -I scripts/metric-audit/tests/test_audit.py
python3 -I scripts/metric-audit/tests/test_scripts.py
```

`python3 -I scripts/check-results.py data` checks the saved dataset reports and writes `data/logs/result-validation-receipt.json`; `--out <file>` writes the receipt elsewhere. See [docs/operations-reference.md](docs/operations-reference.md#deployment-tests-and-result-checking) for deployment test skip rules, `--log` vs. `--skip-log`, and `audit.py --help` inputs.
