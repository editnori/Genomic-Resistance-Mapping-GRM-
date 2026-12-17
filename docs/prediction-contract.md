# Prediction contract (grm-predict-1 and grm-predict-2)

What a published dataset report's final model means on a genome outside its cohort, and what `grm predict` does with it. It scores genomes with a model exactly as `grm learn` fitted it: nothing is refitted, retuned or recalibrated. A row made from the report alone names `"contract": "grm-predict-1"`. A row made with the report's saved models file (`grm predict --models`, Saved models below) names `"contract": "grm-predict-2"`: it adds the field `models_sha256`, and its forest, boosted and lasso scores depend on that second file, so its rows are not grm-predict-1 rows. With `--models`, every row of the run names `grm-predict-2`, SCM and CART rows included.

## The published model

A dataset report (schema 2, `REPORT_SCHEMA` in `src/analysis.rs:43`) holds the final models `grm learn` fits on every sample of the cohort (`final_models`, `src/learn/eval.rs:2129`). Their feature ids are rows of the dataset matrix: `final_plan` (`src/learn/eval.rs:2357`) requires that every row survives `training_candidates` on all samples, so the final models' candidates are the dataset matrix itself. A dataset row is every species-matrix pattern that is identical over the dataset's genomes (`Dataset::project`, `src/matrix.rs:2796`), and so every k-mer with one presence vector over the cohort.

The report lists some features under `features` (`model_features`, `src/analysis.rs:334`). Each entry has:

- `feature`, the dataset row;
- `n_kmers`, how many k-mers the row covers;
- `kmer`, one of them: the first by position of its sampled k-mers on the densest contig of the reference genome chosen for it, read on the contig's strand in capitals (`src/annotate.rs:337`), or, when no reference places the feature, the first of its sampled k-mers in canonical form (`src/annotate.rs:229`). Either way it is a k-mer of the row;
- `bits`, the row's presence over the samples in report order: base64 of the little-endian u64 words, bit i for sample i (`base64`, `src/analysis.rs:311`; written at `src/analysis.rs:886`).

The served copy under `report/datasets/` is the file `grm learn` wrote, byte for byte (`src/report.rs:885`), so either file identifies the same model.

### Which learners are complete

| Learner | Published as | Complete? |
|---|---|---|
| SCM | `models.scm`: `kind` and `rules` (feature, presence) | Always. `model_features` lists every rule's feature. |
| CART | `models.cart.nodes` (value, split feature, children) and `models.cart_depth` | Always. `model_features` lists every split's feature, and the tree was grown to `cart_depth`. |
| Lasso | `models.lasso`: `intercept`, nonzero `coef`, `lambda` | When every nonzero coefficient's feature is listed, or with the report's saved models file. `model_features` lists the 30 largest coefficients by magnitude (`src/analysis.rs:349`), plus any feature listed for another learner. |
| Forest | `models.rf_importance`, the top 50 importances (`src/learn/eval.rs:2200`) | From the report alone, never: no tree is published. With the report's saved models file, always. |
| Boosted trees | `models.gbt_importance`, the top 50 importances | From the report alone, never: no tree is published. With the report's saved models file, always. |

Checked on 2026-11-11 against the 274 served revision-12 reports: every SCM rule and CART split names a listed feature with a valid 31-mer in all 274; the lasso is complete in 142 and incomplete in 132; none publishes a forest or boosted model beyond importances. `grm predict` on each report, with any genome, prints the learners it leaves out and why, which reproduces the lasso count. Decoding the stored `bits` of their own features, the published SCM rules reproduce every greedy step's `covered` and `lost`, and the published CART tree every node's `n` and `n_resistant`, in all 274 (a read-only script outside the tree; changing its bit order breaks the replay in 273 of them).

## A feature's value outside the cohort

Inside the cohort every k-mer of a row has the same presence vector, by construction. On a new genome they need not agree: the genome can carry some k-mers of a row and not others, for example part of a gene, or a variant at one position of a SNP pattern. The candidate definitions are the published k-mer alone, any k-mer of the row, every k-mer of the row, or a share of them. On the cohort they all give the row's bits, so the cohort cannot say which is right.

**Rule.** A feature is present on a genome when the genome carries the feature's published `kmer`, on either strand. A k-mer is found when it occurs in the genome's distinct canonical k-mers at the report's k, counted as `grm count` counts an assembly (`kset::count_file`, `src/kset.rs:28`, with `KmerSpace::for_each_canonical`, `src/dna.rs:108`). Bases other than A, C, G and T break the window (`src/dna.rs:113`), so a k-mer across an N or an IUPAC code is not found. Case is ignored.

**Why this one.** The published k-mer is the only sequence the report commits to. Any other rule needs the species matrix files (`kmers.bin` and the rest), which are not published, so it would make the served report alone unscorable, and it would make the model's input depend on files outside its identity. The published k-mer is also one fixed, exact sequence, so the value does not depend on a threshold.

**Disagreement is counted, not hidden.** When the species matrix the report was learned from is given (`--matrix`), every feature in a row also records `kmers_found`, how many of the row's `n_kmers` k-mers the genome carries, and the row records `partial_features`, the features with some but not all of their k-mers found. Those are exactly the features where the published k-mer, any k-mer and every k-mer can give different values. The model still reads the published k-mer's value.

`grm predict` accepts a matrix only if it rebuilds the report's dataset: the same k, every sample a column, the report's feature and pattern counts, the same `bits` for every model feature, `n_kmers` k-mers per feature and the published k-mer among them.

## A scorable genome

- An assembly, as FASTA (plain or gzip), or a kset `grm count` wrote from one at the report's k. A FASTQ file (reads) is refused: read errors would add k-mers no assembly holds, and `grm count` counts assemblies with every k-mer kept.
- At least one k-mer of length k.
- The genome is of the report's species and would pass the QC `grm curate` applies to cohort genomes (`QcConfig::default`, `src/curate.rs:309`): at most 1,000 contigs, CheckM completeness at least 90 and contamination at most 10, and a length within 25% of the species' median; and the species identity check (docs/species-check.md). `grm predict` cannot check CheckM scores, the species median or the species, so it does not decide this. For a FASTA input, each row records the assembly's length, contigs, GC, N50 and ambiguous bases, and whoever scores a genome applies the QC and the species check before reading its rows.

## Saved models

A report holds the forest and the boosted trees as importances alone, and lists a k-mer for some features only. `grm learn --save-models <dir>`, off by default, also writes each dataset's final forest, final boosted model and whole final lasso to `<dir>/<dataset>.models.json` (`src/saved_models.rs`), and prints that file's SHA-256 on standard error as `<dataset>: saved models sha256 <hex>`. `grm predict --models <file>` applies them.

**Which models.** The file holds the models `final_models` fits for that report, from the same calls, seeds and draws: the forest that `fit_rf_kept` returns with its splits renumbered from screened rows to dataset rows (`src/learn/eval.rs:625`), and the boosted model and lasso as fitted. Keeping them fits nothing again, and the report is the same, byte for byte, but for its `seconds` timers. The flag needs `--force`, so no kept report skips its file. It is refused beside `--fold-file`, `--exp-mic`, `--exp-cohort`, `--exp-inputs`, `--exp-screen`, `--exp-floor` and `--exp-settings`, which write no report or fit no report's final models. A dataset left with too few labels loses its earlier file, as it loses its report.

| Field | Meaning |
|---|---|
| `format` | `grm-models-1` |
| `dataset`, `evaluation_revision`, `input_fingerprint`, `k` | the report's |
| `seed`, `learner_seed` | the report's `eval_config.seed` and `eval_config.learner_seed` |
| `forest` | the trees: per node `value`, `n`, `n_resistant`, `depth` and `split` (`feature`, `gain`, `absent`, `present`) |
| `gbt` | `base`, `logistic` and the trees: per node `feature`, `absent`, `present`, `value`, `gain` |
| `lasso` | `intercept`; `coef`, a list of [feature, weight] pairs, one for every nonzero weight; `lambda`; null when its tuning path was empty |
| `features` | for every feature the three models use, ascending: `feature`, `kmer`, `n_kmers` |

Node 0 is each tree's root. `absent` and `present` are the indexes of the children for a genome without and with the feature. A node with a split is read as a leaf only at depth 4,294,967,295. `logistic` is not read.

The file names no genome and holds no row per genome and no presence pattern over the cohort. A tree node's `n` and `n_resistant` count the training genomes that reach it, as the report's CART nodes do.

**A feature's k-mer.** A feature the report lists keeps the report's `kmer` and `n_kmers`. Any other gets the same rule (`annotate::feature_kmers_as_listed`, `src/annotate.rs:369`) run on the set of unlisted features: a k-mer of its row, read on a reference genome that carries the row. The references are chosen for the set annotated, so had the report listed that feature, its k-mer could have been another k-mer of the same row.

**Held to the report.** Before anything is scored, `grm predict --models` refuses a file that does not name the report's dataset, evaluation revision, seeds, input fingerprint and k; whose forest or boosted model does not give back the report's `rf_importance` or `gbt_importance`, feature, weight bits and order; whose lasso is not the report's, intercept, lambda and every weight bit for bit; or whose feature list is not one entry for each feature the three models use, each k letters long, all A, C, G or T, and, for a listed feature, the report's `kmer` and `n_kmers`; or whose forest or boosted trees are not trees, where each child comes after its parent and inside its tree, and each node but the root is reached once. The refusal names the learner and a count, never a feature; the matrix check, with `--matrix`, names the feature. The report holds no leaf value and no boosted base, so a tree with its children swapped, or another base, gives back the same importances. A changed leaf value, node depth, unlisted k-mer or split outside the top 50 also passes; only the `models_sha256` that `grm learn` printed tells the file apart. `models_sha256` in each row names the file's bytes, which are then the model's identity with `report_sha256`.

**Scores.** The forest's score is the mean of its trees' leaf values (`Forest::predict`, `src/learn/tree.rs:489`). The boosted model's score is the logistic function of its base plus its trees' leaf values (`Gbt::predict_proba`, `src/learn/gbt.rs:213`); one with no tree is the null fit (`gbt_scores`, `src/learn/eval.rs:665`), and `grm predict` makes no call for it. With a file, the lasso is read from it, with the file's k-mers; held to the report's, it is the same lasso, complete whether or not the report lists its features. These are the functions `final_scores` (`src/learn/eval.rs:2224`) scores a matrix column with, on a one-genome matrix of the features' values by the rule above.

## A prediction row

One JSON line per genome and learner:

| Field | Meaning |
|---|---|
| `contract` | `grm-predict-1`; with `--models`, every row of the run names `grm-predict-2`, SCM and CART rows included |
| `dataset` | the report's `id` |
| `report_sha256` | SHA-256 of the report file's bytes: the model's identity |
| `models_sha256` | in a `grm-predict-2` row alone: SHA-256 of the saved models file's bytes |
| `input_fingerprint` | the report's own input fingerprint |
| `evaluation_revision` | the report's evaluation revision |
| `k` | the report's k |
| `genome` | the kset's name, or the FASTA file name without `.gz` and its last extension |
| `source` | the file read |
| `assembly` | length, contigs, gc, n50, ambiguous, for a FASTA input; null for a kset |
| `learner` | `scm`, `cart` or `lasso`, and with `--models` also `rf` and `gbt` |
| `call` | `resistant` or `susceptible`; null for a lasso with no coefficient or a boosted model with no tree |
| `score` | CART's leaf value, the forest's mean leaf value, or the boosted model's or the lasso's probability; null for the SCM and for those two null fits |
| `features` | per feature the learner reads: `feature`, `kmer`, `found`, `n_kmers`, `kmers_found` (null without a matrix) |
| `partial_features` | features found in part; null without a matrix |

The SCM's call is its conjunction or disjunction of presence and absence terms (`ScmModel::predict`, `src/learn/scm.rs:80`). CART's score is the value of the leaf the genome reaches with nodes at `cart_depth` taken as leaves (`Tree::predict`, `src/learn/tree.rs:258`). The lasso's score is the logistic function of the intercept plus the coefficients of the features found (`LassoModel::predict_proba`, `src/learn/lasso.rs:104`); a lasso with no coefficient is the null fit (`lasso_scores`, `src/learn/eval.rs:672`), and `grm predict` makes no call for it: `call` and `score` are null. A score at or above 0.5 is a resistant call, the cutoff evaluation scores every learner with (`src/learn/eval.rs:1093`). `grm predict` uses these functions themselves on a one-genome matrix of feature values, so a learner with a fitted model cannot be applied differently from how it was evaluated.

The null fit is the one case where the two differ. From evaluation revision 14, a cross-validation fold whose model is null scores each of its genomes at the share of resistant genomes in the fold's training set (`pool_folds`, `src/learn/eval.rs:1020`), so that every learner is scored on the same genomes (docs/equal-scoring.md). That is a rule for scoring folds. It reads nothing from the genome, so `grm predict` does not apply it to a final model, at any revision.

## Refused

- A report whose `schema` is not 2, whose own evaluation audit is not valid, or whose k is outside 5..=32.
- A learner whose published form is not complete: a rule, split (above `cart_depth`) or nonzero coefficient on a feature the report does not list, or whose listed `kmer` is not k letters of A, C, G and T. Without `--learners`, such a learner is left out with its reason on standard error; named in `--learners`, it is refused. A report with no complete learner is refused.
- `rf` or `gbt` named in `--learners` without `--models`: the report holds their importances alone.
- A saved models file that does not match the report, or one whose random forest contains zero trees. An empty forest stops prediction even if the report lists no feature importances.
- A kset counted at another k, a FASTQ file, a genome with no k-mer.
- A matrix that does not rebuild the report's dataset (above).

Rows are written only after every genome is scored, so a refusal leaves no partial output.

## Not claimed

- A call outside the cohort is what the frozen model gives for the published k-mers found and not found. It is a marker-level statement: it says which k-mers were found, not that any of them causes resistance.
- No calibration outside the cohort. Scores and calls carry the cross-validated metrics of their report only as a description of that cohort; on genomes from other studies, error rates are unmeasured until such genomes with laboratory phenotypes are scored.
- No clinical use.
- From the report alone the forest and boosted models are not scored. With a saved models file they are scored as `grm learn` fitted them, but `grm report` serves no such file today, so only whoever holds the file can check a `grm-predict-2` row. A forest or boosted model refitted from the cohort is a new model, not the saved one, and a row from it would need its own identity.
- The published k-mer was chosen by annotation for readability, not for robustness across studies; another k-mer of the same row could be found where it is not. `kmers_found` shows how often that happens; it does not change the call.

## Replay check

On the cohort the rule must give back the report's own model. `predict_replays_the_final_models_on_their_own_cohort` (`src/main.rs` tests) runs `grm count`, `structure`, `matrix` and `learn` on a synthetic species of 60 genomes, then `grm predict` on every cohort genome's FASTA with the matrix. Every feature's values over the cohort equal its published `bits`, every genome gets the final SCM's, CART's and lasso's fitted calls and scores, no feature is found in part, and the published SCM uses a presence and an absence term on a block that half its carriers hold reverse-complemented. The unit tests in `src/predict.rs` cover a feature found in part, a k-mer broken by a non-ACGT byte, both strands, and each refusal.

For saved models, `the_saved_models_score_genomes_as_the_final_models_do` (`src/saved_models.rs` tests) runs `grm learn` on a made-up species of 40 genomes without and then with `--save-models`. The report is the same but for its timers, and no forest or boosted fit runs again. Every cohort genome, read from its FASTA, gets from the saved forest, boosted model and lasso the score `final_scores` gives its matrix column, bit for bit, 40 of 40 for each. Four genomes outside the cohort, carrying the label block forward, reverse-complemented, in part or not at all, get the score `final_scores` gives a column of their features' values found by text search on both strands. The other tests there check every saved k-mer against its row and the annotation rule, refuse each kind of file that is not the report's own, and score no null fit.
