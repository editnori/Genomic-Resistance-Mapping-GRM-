# Release summary: the main numbers of a GRM release

Four scripts in `scripts/release-summary/` compute the main numbers of a GRM release from two of its public files: `index.json` and the directory `intervals/`. A fifth reads the same files by the acceptance wording of FDA's 2009 guidance for susceptibility test systems. A sixth script puts two releases side by side. A seventh reads, from `index.json` alone, how many lab records, genomes, genome-and-drug pairs and datasets each step of curation keeps. Nothing is fitted and no genome is read.

The outputs for revisions 12 and 14 are committed under `reference/release-summary/`, and the seventh script's output for revision 14 only. The README there names each release asset and the sha256 of each input and output.

These are retrospective analyses with internal cross-validation on one public database. Each release has 274 datasets in 23 species. A dataset is one species and one drug.

## The inputs

`index.json` has one row per dataset. Each row gives each learner's balanced accuracy (the mean of sensitivity and specificity) on the random split and on the lineage split. It gives the learner's very major error (VME: the share of resistant genomes called susceptible) and its major error (ME: the share of susceptible genomes called resistant). The row also names the best learner and gives the known-gene rule's figures.

`intervals/<dataset>.json` gives the counts behind VME and ME (`x` errors out of `n` genomes) for each learner on each split and for the known-gene rule. Each rate has an exact 95% interval (Clopper-Pearson).

The random split assigns genomes to folds at random. The lineage split holds out whole lineages, so it is the stricter of the two. The five learners are the set covering machine (`scm`), the decision tree (`cart`), the random forest (`rf`), boosted trees (`gbt`) and the lasso (`lasso`).

The best learner of a dataset is the release's own choice, named in the index. Of the five, it is the one with the highest random-split balanced accuracy among those scored on every genome on every split that ran. Revision 12 leaves a learner with a no-call out of that choice. In revision 14 a flagged learner is scored on every genome and competes ([equal-scoring.md](equal-scoring.md)).

The known-gene rule calls a genome resistant from the genes a catalog lists. It is fitted on nothing, so its one score answers for both splits.

Each script reads the release's revision from `evaluation_revision` in the index. Each understands revisions 12 and 14 and stops with a message on any other.

## The outputs

**`uncertainty.json`** comes from `python3 -I scripts/release-summary/uncertainty.py INDEX.json INTERVALS_DIR [--reps N]`. It has these parts:

- **checks.** Every intervals file has the index's revision and names its dataset, and its counts reproduce the index's VME and ME.
- **medians.** The median balanced accuracy of each learner on each split, over the datasets where the learner has a score.
- **gaps.** For each learner, the median over datasets of the random-split score minus the lineage-split score. The difference is paired: both scores come from the same dataset.
- **paired_lineage.** The median paired difference on the lineage split between the set covering machine and each other learner, with the number of datasets where the set covering machine is at least as high.
- **selection.** The best learner's lineage score against each fixed learner, and against the highest lineage score any of the five reaches on the same dataset. That highest score is an oracle: no one can know it before scoring.
- **shares** and **catalog.** The share of datasets where the best learner is ahead of the known-gene rule, and the median difference between them, on each split.
- **error_bars.** The error-limit counts described below.

Each median and share has two bootstrap 95% intervals, which are percentile intervals over resamples drawn with replacement. `ci95_datasets` resamples datasets as if they were independent. `ci95_species` resamples whole species: a resample draws 23 species with replacement and takes every dataset of each species drawn.

Datasets of one species share genomes and lineages, so the species interval is the one to quote. Each interval leaves the same number of resamples outside each end. The output records the seed (20261111) and the number of repetitions (4000 by default), so a run gives the same output for the same input.

**`summary.json`** comes from `python3 -I scripts/release-summary/summary.py INDEX.json INTERVALS_DIR`. It holds the same medians without intervals, taken over the datasets where a learner has both splits. It counts the datasets where the best learner drops by more than 5 and by more than 10 points from the random to the lineage split, and how often each learner is the best. It gives the best learner against the known-gene rule on each split, and the best learner's error-limit counts from the index's point estimates.

It also gives the medians by species, by drug class (classes with at least 5 datasets) and by cohort size (thirds of the datasets by genome count). The script does not read the intervals directory. It takes the argument so that every script has the same command line.

**`catalog.json`** comes from `python3 -I scripts/release-summary/catalog.py INDEX.json INTERVALS_DIR`. It sorts the datasets into bands by the known-gene rule's own balanced accuracy: under 0.55, 0.55 to 0.70, 0.70 to 0.85, 0.85 and up. A band holds its lower edge and not its upper one, so a rule at exactly 0.70 is in "0.70 to 0.85".

For each band it gives the datasets, how often the best learner is ahead on each split, how often the rule is ahead or within 2 points on the lineage split, and the median lineage difference (best learner minus rule). It also counts the datasets where the rule makes a constant call.

Where the rule sits under 0.55, the output says how the rule fails. It finds under 20% of the resistant genomes (sensitivity under 0.2), or it calls over 80% of the susceptible genomes resistant (specificity under 0.2), or neither.

The bands split the datasets on an outcome. A rule that scored high by chance on a small dataset is sorted into a high band, so the bands describe the data and are not a test.

**`index-counts.json`** comes from `python3 -I scripts/release-summary/index_counts.py INDEX.json INTERVALS_DIR`. For each row of each intervals file it rebuilds the two denominators and the two error counts from index fields alone, and compares them with the file's `x` and `n`. The denominators follow the release's scoring rule.

In revision 12, and on an unflagged row of revision 14, a learner row leaves out its `no_call` genomes. Those are the genomes of folds where the fitted model learned nothing. VME's `n` is the resistant genomes less the resistant no-calls, and ME's `n` is the susceptible genomes less the susceptible no-calls.

In revision 14, a learner row whose split entry carries `null_fits_scored: true` is scored on every genome ([equal-scoring.md](equal-scoring.md)). Each `n` is every genome of the class. In both cases `x` is the rate times `n`, rounded. The known-gene rule has no no-calls.

The file also counts the labels GRM inferred from a MIC (a minimum inhibitory concentration a laboratory measured), from the index field `labels_from_mic_excluded`. A dataset's value is the number of genomes in its species' genome matrix, the genomes GRM downloaded and read for that species, that have no reported resistant or susceptible call for the drug but have a MIC, from which GRM inferred a call with its own cutoff. No learner trains or is scored on those labels (`src/analysis.rs`). A label is one genome and one drug, so one genome can count in several datasets. The count is of labels and datasets. It says nothing about how any isolate should be treated.

The block `labels_from_mic_excluded` gives four counts: the datasets whose index entry holds the field, the datasets without it, the datasets where the value is above zero, and the total of such labels. The last two are over the datasets that hold the field, and they are null when none does. A dataset without the field is counted as without it and never as zero.

**`guidance.json`** comes from `python3 -I scripts/release-summary/guidance.py INDEX.json INTERVALS_DIR`. It reads the release's error rates by the acceptance wording of FDA's 2009 guidance, beside the release's own screen. The section "The guidance's wording" below says what it holds.

**`path.json`** comes from `python3 -I scripts/release-summary/path.py INDEX.json INTERVALS_DIR`. It reads the index alone and takes the second argument so that every script has the same command line. It gives the counts of the index's `funnel` block under plain keys, sums over the index's species rows and dataset rows, and two checks: genomes with a record equal those that pass the quality checks, plus those without metadata, plus those that fail a check; and the five kinds of genome-and-drug pair add up to the pairs. A failed check stops the script with exit status 1 and names both sides, and so does a value that is not a count. An index with no `funnel` block gives null for that block, never zeros. The section "Curation path" below gives the counts.

**`compare.py`** takes two outputs: `python3 -I scripts/release-summary/compare.py A/uncertainty.json B/uncertainty.json` prints the numbers of two `uncertainty.json` files side by side, one line per statistic. It recomputes nothing.

## The error limits

The error limits are VME at most 1.5% and ME at most 3%. They are an adapted research screen. They are not an applicable FDA criterion, and meeting them does not make a learner fit for clinical use.

For each learner, split and dataset, the script sorts the dataset into one of three classes by the exact 95% intervals:

- **shown to meet both:** the upper bound of VME is at most 1.5% and the upper bound of ME is at most 3%. An upper bound exactly at the limit meets it.
- **shown to miss one:** the lower bound of VME is over 1.5%, or the lower bound of ME is over 3%. A lower bound exactly at the limit does not miss it.
- **not decided:** every other dataset.

The three classes add up to the datasets with both rates. The output also counts the datasets whose point estimates meet both limits. A dataset with no very major error can be shown to meet the VME limit only if it has enough resistant genomes for the exact upper bound to fall to 1.5% or below: a dataset needs at least 245 resistant genomes. 132 datasets of each release have that many.

## The numbers for revisions 12 and 14

Every number in these tables comes from the files under `reference/release-summary/`. `tests/release_summary/test_document.py` rebuilds each table from those files and fails if the document differs. Values are rounded to 4 decimals as the files hold them. A cell "a / b" gives revision 12, then revision 14. Each interval is the species bootstrap interval.

Median balanced accuracy, from `uncertainty.json`, key `medians`:

| Learner | Split | Datasets | Revision 12 | Revision 14 |
| --- | --- | --- | --- | --- |
| Set covering machine | random | 274 / 274 | 0.9165 (0.8914 to 0.9330) | 0.9165 (0.8914 to 0.9330) |
| Set covering machine | lineage | 268 / 268 | 0.8708 (0.8418 to 0.9036) | 0.8708 (0.8418 to 0.9036) |
| Decision tree | random | 274 / 274 | 0.9092 (0.8846 to 0.9281) | 0.9092 (0.8846 to 0.9281) |
| Decision tree | lineage | 268 / 268 | 0.8684 (0.8199 to 0.8965) | 0.8684 (0.8199 to 0.8965) |
| Random forest | random | 274 / 274 | 0.8970 (0.8676 to 0.9178) | 0.8970 (0.8676 to 0.9178) |
| Random forest | lineage | 268 / 268 | 0.8124 (0.7558 to 0.8510) | 0.8124 (0.7558 to 0.8510) |
| Boosted trees | random | 274 / 274 | 0.9139 (0.8884 to 0.9377) | 0.9139 (0.8884 to 0.9377) |
| Boosted trees | lineage | 268 / 268 | 0.8459 (0.8131 to 0.8924) | 0.8409 (0.7849 to 0.8905) |
| Lasso | random | 274 / 274 | 0.9161 (0.8944 to 0.9335) | 0.9161 (0.8941 to 0.9335) |
| Lasso | lineage | 268 / 268 | 0.8567 (0.8126 to 0.9030) | 0.8565 (0.8107 to 0.9028) |
| Best learner | random | 274 / 274 | 0.9293 (0.9056 to 0.9487) | 0.9293 (0.9068 to 0.9495) |
| Best learner | lineage | 268 / 268 | 0.8790 (0.8451 to 0.9041) | 0.8768 (0.8438 to 0.9036) |

Median paired drop from the random split to the lineage split, from `uncertainty.json`, key `gaps`:

| Learner | Datasets | Revision 12 | Revision 14 |
| --- | --- | --- | --- |
| Set covering machine | 268 / 268 | 0.0242 (0.0116 to 0.0436) | 0.0242 (0.0116 to 0.0436) |
| Decision tree | 268 / 268 | 0.0293 (0.0134 to 0.0489) | 0.0293 (0.0134 to 0.0489) |
| Random forest | 268 / 268 | 0.0504 (0.0297 to 0.0782) | 0.0504 (0.0297 to 0.0782) |
| Boosted trees | 268 / 268 | 0.0463 (0.0247 to 0.0735) | 0.0519 (0.0272 to 0.0875) |
| Lasso | 268 / 268 | 0.0376 (0.0163 to 0.0624) | 0.0394 (0.0161 to 0.0658) |
| Best learner | 268 / 268 | 0.0371 (0.0177 to 0.0552) | 0.0377 (0.0193 to 0.0570) |

Median paired difference on the lineage split, from `uncertainty.json`, key `paired_lineage`:

| Set covering machine minus | Datasets | Revision 12 | Revision 14 | Set covering machine at least as high |
| --- | --- | --- | --- | --- |
| Decision tree | 268 / 268 | 0.0026 (0.0000 to 0.0085) | 0.0026 (0.0000 to 0.0085) | 180 / 180 |
| Random forest | 268 / 268 | 0.0247 (0.0144 to 0.0379) | 0.0247 (0.0144 to 0.0379) | 191 / 191 |
| Boosted trees | 268 / 268 | 0.0046 (0.0000 to 0.0124) | 0.0100 (0.0014 to 0.0191) | 162 / 174 |
| Lasso | 268 / 268 | 0.0020 (0.0000 to 0.0082) | 0.0046 (0.0000 to 0.0118) | 160 / 165 |

The cost of choosing the best learner on the random split, from `uncertainty.json`, key `selection`:

| Statistic | Datasets | Revision 12 | Revision 14 |
| --- | --- | --- | --- |
| Lineage score of the best learner | 268 / 268 | 0.8790 (0.8451 to 0.9041) | 0.8768 (0.8438 to 0.9036) |
| Highest lineage score of the five | 268 / 268 | 0.8966 (0.8591 to 0.9204) | 0.8966 (0.8591 to 0.9204) |
| Highest of the five minus the best learner | 268 / 268 | 0.0024 (0.0002 to 0.0047) | 0.0026 (0.0002 to 0.0049) |

Error-limit classes, from `uncertainty.json`, key `error_bars.rows`:

| Learner | Split | Datasets | Point within both | Shown to meet both | Shown to miss one | Not decided |
| --- | --- | --- | --- | --- | --- | --- |
| Best learner | random | 274 / 274 | 13 / 13 | 2 / 2 | 216 / 214 | 56 / 58 |
| Best learner | lineage | 268 / 268 | 6 / 6 | 0 / 0 | 239 / 239 | 29 / 29 |
| Set covering machine | random | 274 / 274 | 10 / 10 | 2 / 2 | 232 / 232 | 40 / 40 |
| Set covering machine | lineage | 268 / 268 | 5 / 5 | 0 / 0 | 240 / 240 | 28 / 28 |
| Decision tree | random | 274 / 274 | 10 / 10 | 2 / 2 | 235 / 235 | 37 / 37 |
| Decision tree | lineage | 268 / 268 | 8 / 8 | 0 / 0 | 238 / 238 | 30 / 30 |
| Random forest | random | 274 / 274 | 7 / 7 | 1 / 1 | 250 / 250 | 23 / 23 |
| Random forest | lineage | 268 / 268 | 3 / 3 | 0 / 0 | 257 / 257 | 11 / 11 |
| Boosted trees | random | 274 / 274 | 7 / 7 | 1 / 1 | 225 / 225 | 48 / 48 |
| Boosted trees | lineage | 268 / 268 | 6 / 6 | 1 / 1 | 244 / 244 | 23 / 23 |
| Lasso | random | 274 / 274 | 8 / 8 | 1 / 1 | 231 / 231 | 42 / 42 |
| Lasso | lineage | 268 / 268 | 5 / 5 | 0 / 0 | 241 / 242 | 27 / 26 |
| Known-gene rule | random | 253 / 253 | 8 / 8 | 0 / 0 | 235 / 235 | 18 / 18 |
| Known-gene rule | lineage | 249 / 249 | 8 / 8 | 0 / 0 | 231 / 231 | 18 / 18 |

The best learner against the known-gene rule, from `catalog.json`, key `bands`:

| Rule's balanced accuracy | Datasets | Best learner ahead, random split | Best learner ahead, lineage split | Rule ahead or within 2 points, lineage split | Median lineage difference |
| --- | --- | --- | --- | --- | --- |
| under 0.55 | 104 / 104 | 103 / 104 | 98 / 95 of 101 / 101 | 4 / 6 | 0.3561 / 0.3465 |
| 0.55 to 0.70 | 36 / 36 | 36 / 36 | 28 / 28 of 36 / 36 | 8 / 8 | 0.2339 / 0.2339 |
| 0.70 to 0.85 | 32 / 32 | 23 / 23 | 15 / 13 of 32 / 32 | 18 / 20 | -0.0043 / -0.0471 |
| 0.85 and up | 81 / 81 | 35 / 35 | 11 / 11 of 80 / 80 | 74 / 74 | -0.0244 / -0.0244 |
| 0.55 and up | 149 / 149 | 94 / 94 | 54 / 52 of 148 / 148 | 100 / 102 | -0.0103 / -0.0113 |
| all | 253 / 253 | 197 / 198 | 152 / 147 of 249 / 249 | 104 / 108 | 0.085 / 0.0694 |

The rule has an entry on 253 datasets. Its balanced accuracy is exactly 0.5 on 59 of them: it calls nothing resistant on 29 and everything resistant on 30. These counts are the same in both releases (`catalog.json`, key `rule`).

In both releases the counts of all 6424 error rates of the 3212 intervals rows rebuild from the index with 0 mismatches. In revision 14, 122 learner rows carry the flag, and each of them has a no-call count. (`index-counts.json`.)

In both releases the index records `labels_from_mic_excluded` on 274 of its 274 datasets. On 64 of them GRM inferred at least one label from a MIC and left it out of training and scoring, 1010 labels in all. (`index-counts.json`, key `labels_from_mic_excluded`.)

Between the two releases, only rows that involve boosted trees, the lasso or the best learner change. Those are the two learners that can have a null fit, and the best learner can be one of them ([equal-scoring.md](equal-scoring.md)).

## The guidance's wording

The error limits above are adapted from FDA's 2009 guidance for antimicrobial susceptibility test systems: "Class II Special Controls Guidance Document: Antimicrobial Susceptibility Test (AST) Systems", issued August 28, 2009. The guidance's own acceptance wording is looser than the release's screen. `guidance.json` reads each release by that wording, beside the screen.

**The text.** The guidance says: "FDA considers the following to be acceptable performance for the clinical data for AST devices for all organisms appropriate for testing". Two of the parts it lists concern the error rates:

> A maj rate of < 3% based on the number of susceptible organisms tested.

> A vmj rate based on the number of resistant organisms tested. Table 8 lists the numbers of very major discrepancies as a function of the total number of resistant organisms tested with proposed statistical criteria for acceptance that include an upper 95% confidence limit for the true vmj rate of < 7.5% and the lower 95% confidence limit for the true vmj < 1.5%.

A major discrepancy (maj) is a susceptible organism called resistant, and a very major discrepancy (vmj) is a resistant organism called susceptible. They are the release's ME and VME. The guidance's Table 8 gives "Exact confidence intervals based on the binomial distribution". Its first row is 48 resistant organisms with 0 discrepancies and an interval of 0.00 to 7.40%.

The guidance also says what it does not cover:

> This document does not apply to devices intended for testing anti-mycobacterial, anti-viral, or anti-fungal agents …

> This document does not apply to devices detecting genomic features that confer antimicrobial resistances, …

**The rule.** A row meets the guidance's wording when all three parts hold. Each part is strict, as the guidance writes it:

- the upper bound of the exact 95% interval of VME is under 7.5%;
- the lower bound of that interval is under 1.5%;
- the ME rate, x / n, is under 3%.

An upper bound of exactly 7.5%, a lower bound of exactly 1.5% or an ME rate of exactly 3% does not meet. The interval is the one the release serves: the exact (Clopper-Pearson) binomial interval, the kind Table 8 names.

The script reads the same rows as the error-limit classes: each learner, the best learner and the known-gene rule on each split, over the datasets with both rates. For each it counts the datasets that meet each part, the two VME parts together, and all three. It gives that total again without the *M. tuberculosis* datasets.

Beside these counts it gives the release's three screen classes, which equal those of `uncertainty.json`. For the best learner on each split, it lists the datasets that meet the wording, with the learner, the VME count and interval and the ME count and rate. The output states the limits it applied as numbers.

The wording asks less than the screen in two ways. The screen needs the upper bound of VME at or under 1.5%, and the wording needs it under 7.5%, with the lower bound under 1.5%. The screen needs the upper bound of ME at or under 3%, and the wording needs the rate itself under 3%.

The guidance's other parts of acceptable performance, on essential and category agreement and on the growth failure rate, are not read.

**The counts.** Every number here comes from the `guidance.json` files, and `tests/release_summary/test_document.py` checks each against them. A cell "a / b" gives revision 12, then revision 14. The last column is the screen's "shown to meet both", as in the error-limit table.

| Split | Learner | Datasets | Meet the guidance's wording | Shown to meet the release's screen |
| --- | --- | --- | --- | --- |
| random | Best learner | 274 / 274 | 22 / 22 | 2 / 2 |
| random | Set covering machine | 274 / 274 | 16 / 16 | 2 / 2 |
| random | Decision tree | 274 / 274 | 17 / 17 | 2 / 2 |
| random | Random forest | 274 / 274 | 8 / 8 | 1 / 1 |
| random | Boosted trees | 274 / 274 | 17 / 17 | 1 / 1 |
| random | Lasso | 274 / 274 | 14 / 14 | 1 / 1 |
| random | Known-gene rule | 253 / 253 | 7 / 7 | 0 / 0 |
| lineage | Best learner | 268 / 268 | 14 / 14 | 0 / 0 |
| lineage | Set covering machine | 268 / 268 | 12 / 12 | 0 / 0 |
| lineage | Decision tree | 268 / 268 | 13 / 13 | 0 / 0 |
| lineage | Random forest | 268 / 268 | 3 / 3 | 0 / 0 |
| lineage | Boosted trees | 268 / 268 | 9 / 9 | 1 / 1 |
| lineage | Lasso | 268 / 268 | 11 / 11 | 0 / 0 |
| lineage | Known-gene rule | 249 / 249 | 7 / 7 | 0 / 0 |

By the guidance's wording, the best learner meets on 22 datasets of the random split and 14 of the lineage split, in both releases. By the release's screen, it is shown to meet on 2 and 0. On every row of the table, the count that meets the wording is the same in both releases. The best learner's lists of the datasets that meet are the same as well.

**The limits of this reading.** It is not a regulatory test. The guidance does not apply to devices that detect genomic resistance features, and it does not apply to anti-mycobacterial agents. This is a reading of the release by the guidance's wording, and no more. Nothing is validated, and nothing passes or fails a regulatory test.

Neither reading is an FDA criterion for these models. The release's screen stays an adapted research screen. The guidance's wording, as applied here, is not a criterion that applies to these models either.

This reading was added after the results were read. It was chosen after the numbers of both releases were known, so it is not a planned test.

The counts are not over every organism tested by a reference method. The guidance divides the major rate by the "Total # susceptible organisms by reference method", and the very major rate by the "Total # resistant organisms by reference method". In both revisions, a genome's class is the label the public database reports, not the result of a reference method run for the study.

Revision 12 leaves a learner's no-call genomes out of its row. Of the rows read here, 122 count fewer genomes than their class: boosted trees on 8 datasets of the random split and 57 of the lineage split, and the lasso on 10 and 47. None of them is the best learner's row: a learner with a no-call is left out of the choice ([equal-scoring.md](equal-scoring.md)).

In revision 14, the 122 learner rows that carry the flag are scored on every genome, and every row read here counts every genome of its class.

The exact intervals treat related genomes as independent. As the limits below say, each interval is narrower than the data support. Its upper bound is too low, which makes the upper part easier to meet. Its lower bound is too high, which makes the lower part harder to meet.

Table 8 starts at 48 resistant organisms. With fewer, even zero very major errors give an exact upper bound of 7.5% or more, so the dataset cannot meet the wording. The best learner counts fewer than 48 resistant genomes on 37 datasets of the random split and 33 of the lineage split in both releases, and the known-gene rule on 34 and 32. The output gives the count for each row (`vme_n_under_table_8`).

The *M. tuberculosis* datasets are outside the guidance, because they test anti-mycobacterial drugs. There are 22 of them on every learner row of both splits, and 9 on each split of the known-gene rule. None of them meets the wording on any row of either release, so each count without them equals the count with them.

The best learner's random-split count carries its choice. The best learner is chosen by its random-split score, and balanced accuracy is one minus the mean of VME and ME. The choice therefore favors low errors on the same folds, and the best learner's random-split count is biased upward, as its median is.

## Curation path

A release's `index.json` counts, in its `funnel` block and its species rows, how many lab records, genomes, genome-and-drug pairs and datasets each step of curation keeps, and how many most steps leave out. The lab records are those of BV-BRC, the Bacterial and Viral Bioinformatics Resource Center.

`path.json` gives these counts for revision 14. Revision 12 has no committed `path.json`. `tests/release_summary/test_document.py` rebuilds every row of this table from `reference/release-summary/rev14-274-20261112/path.json`. The steps are in the code's order.

| Step | Count | Left out |
| --- | --- | --- |
| Lab records | 1,285,111 | |
| Genomes those records cover | 123,503 | |
| Genomes that pass quality checks | 118,992 | 4,491 genomes fail a check and 20 have no metadata |
| Genome-and-drug pairs on those genomes | 1,063,628 | 9,756 records on any genome name a drug class, no antibiotic or an unresolved name; the other records on the 4,511 genomes that did not pass are skipped with no count; 42,695 records on passing genomes have no call and no MIC |
| Pairs with a reported resistant or susceptible call | 611,826 | 295,219 pairs have a label worked out from a MIC, 137,151 have no label, 15,609 are intermediate only and 3,823 conflict |
| Datasets curated | 277 | species and drug combinations with under 25 resistant or under 25 susceptible genomes; the index does not count them |
| Genomes analyzed | 23,757 | passing genomes with no unconflicted reported resistant or susceptible call on a drug of one of their species' datasets, then genomes past the cap of 2,000 a species; the index counts neither |
| Datasets with a report | 274 | 3 of 277 datasets have one class under 25 among the genomes kept |

The rows are stages in four units: lab records, genomes, genome-and-drug pairs and datasets. Within one unit each later count nests inside the earlier one. Where a step's left-out counts share its unit, they add up to the difference from the step before it in that unit.

The path starts from every antimicrobial resistance record of the download, 1,285,111 lab records (`src/curate.rs:576-579`). Those records name 123,503 genomes, each counted once (`src/curate.rs:598-604`).

The quality checks then judge each genome in a fixed order. A genome with no metadata leaves first, 20 genomes (`src/curate.rs:606-609`). The species check runs next, before the other checks (`src/curate.rs:610-617`), and then come the species name (`src/curate.rs:618-625`) and the checks of `src/curate.rs:545-565`. The index writes the reasons of the 4,491 genomes that fail a check as `BV-BRC quality: Poor` 3,164, `CheckM completeness low` 633, `CheckM contamination high` 599, `species check: sequence is another species` 80, `genome length off species median` 14 and `no species` 1. 118,992 genomes pass (`src/curate.rs:636`).

Three filters run on the records before they join into pairs. The name check runs first, on every record of every genome (`src/curate.rs:652-668`), so records dropped by name are counted on every genome, whether it passes or not. 9,756 records leave there: 8,709 name a drug class, 652 name something that is no antibiotic and 395 carry a name that is not resolved.

A record on a genome that did not pass is then skipped with no count (`src/curate.rs:670-672`). Records with no call and no MIC are counted on passing genomes only, 42,695 records (`src/curate.rs:673-677`).

The records left, each naming an antibiotic on a passing genome with a call or a MIC, join into one pair for each genome and drug, 1,063,628 pairs (`src/curate.rs:679-680`).

Each pair then falls in one of five kinds (`src/curate.rs:753-792`). 611,826 have a reported resistant or susceptible call, 295,219 have a label worked out from a MIC, 137,151 have no label, 15,609 are intermediate only and 3,823 conflict. The five add up to the 1,063,628 pairs.

A species and drug make a dataset when at least 25 of its genomes have an unconflicted reported resistant call and 25 a susceptible one, 277 datasets (`src/curate.rs:802-813`). This rule of 25 and 25 runs before the cap.

The cap then keeps at most 2,000 genomes a species (`src/main.rs:39-40`). It picks among the genomes with an unconflicted reported resistant or susceptible call on the drug of one of their species' datasets (`src/curate.rs:904-921`, `src/curate.rs:942-962`). The index has no count of the genomes the cap picks among.

The genomes analyzed are those of each species' genome matrix, 23,757 genomes in all (`src/report.rs:783-787`, `src/report.rs:995`). The highest count of any species is 2,000, and 8 of the 23 species sit at it.

The rule of 25 and 25 runs again on the genomes kept (`src/analysis.rs:1884-1899`, `src/analysis.rs:958-962`). 274 of the 277 datasets have a report, and the other 3 have one class under 25 genomes (`README.md:149`).

The species rows also count 113,547 genomes with a label of any kind on any drug, intermediate calls and labels worked out from a MIC included (`src/report.rs:984-995`). That count is no step of the path.

Each count of genomes here describes what laboratories deposited in BV-BRC. None of them says how common resistance is.

The table has no row for 80,967 genomes. A committed page counts 80,967 genomes with a scorable label and says the release's cap of 2,000 leaves out 57,206 (`docs/assumption-plan.md:7`). The index has no key for either count, and every row of the table comes from the index.

**Differences.** Three counts of committed pages differ from the index's. Two were counted on a rebuilt copy of the release's table. The third is not traced.

The table revision 14 was curated from was not found. The copy was rebuilt on 21 Nov 2026 from a new download, cut to 1,285,111 lab records, the count the index gives (`docs/assumption-plan-later-records.md:9`). Its counts are in `reference/release-summary/rebuilt-table-20261121/`. Three of them differ from the index's before the pairs, and with them the count of genomes that pass.

| Count | Index | Copy |
| --- | --- | --- |
| Genomes that fail the species check | 80 | none: the copy ran no species check |
| Genomes that fail on length | 14 | 15 |
| Records with a name not resolved | 395 | 433: the copy had GRM's own list of drug names alone |

With no species check, the index's 80 genomes go on to the other checks (`src/curate.rs:610-617`). The counts fit 79 of them passing and 1 failing on length, and no committed file names the genomes. Another reading fits too: all 80 pass, and one other genome fails on length because a median or a length moved between the two downloads of the genome metadata (`src/curate.rs:583-596`). Either way 119,071 genomes pass in the copy, 79 more than the index's 118,992 (`docs/assumption-plan-corrections.md:53`).

- **Pairs.** `docs/assumption-plan.md:40` counts 1,064,823 pairs; the index counts 1,063,628. The first is the copy's count, 1,195 pairs more.
- **Genomes.** `docs/assumption-plan.md:7` gives 80,967 genomes less the 57,206 the cap leaves out, which is 23,761; the index counts 23,757 genomes analyzed. 80,967 and 57,206 are the copy's, so 23,761 is too. So is that line's 41,627, and its 94 datasets were counted on the copy.

The 4 genomes are in two species under the cap. *Acinetobacter baumannii* has 1,705 genomes in the copy and 1,702 in the release, and *Enterobacter cloacae* has 271 and 270 (`cap-species.tsv`, `reference/input-arms/page-builds.tsv`). A run of 30 Oct 2026 with the October species check took the same 3 and 1 from those two species (`docs/species-check.md:403`).

A species at the cap stays at 2,000. In 4 of them the copy's 2,000 differ from the release's, by 4, 68, 2 and 1 genomes, and that line names no species (`docs/cap-arms.md:29`).

No committed file gives the release's own count of the genomes the cap picks among. If the species check took those 4, as on the run of 30 Oct, it takes at least 4 genomes from the 80,967 and at most its 80. The other list of drug names and the newer download of genome metadata can move the count too, and no file counts by how much.

**Not traced.** `docs/species-check.md:100` counts 96 failures among 35,231 genomes the species check judged; the index counts 80 genomes that fail the species check. Neither side is asserted.

One lead, and no more: beside the 79 failures of the October file, now lost, that page counts 1 more in *Klebsiella pneumoniae* and 16 more in *Salmonella enterica* (`docs/species-check.md:105`, `:108`, `:110`). 79 and 1 make 80, and 16 more make 96. The index does not record which file the release read.

A genome the species check never judged passes that step, since only a genome on the check's list of failures leaves (`src/curate.rs:610-617`). The check judged every genome in the reports, 23,757, and none of them fails (`docs/species-check.md:114`).

## Limits

- **The species intervals are rough.** The species bootstrap has 23 clusters, and some species hold many datasets. A percentile interval from so few clusters is approximate. Read it to one decimal of a point at most.
- **The exact intervals treat related genomes as independent.** The Clopper-Pearson interval assumes each genome is an independent draw. Genomes of one lineage or one study are not. The intervals are therefore narrower than the data support, and too many datasets are counted as shown.
- **One fold draw per dataset.** Each report scores one assignment of genomes to folds. Another draw would move each score, and the scripts cannot see by how much.
- **The best of five is chosen on the folds that score it.** The best learner is the one with the highest random-split score, and that same score is reported for it. Its random-split median is therefore biased upward. Its lineage score is not used to choose it.
- **The bands split on an outcome.** See catalog.json above.
- **Clindamycin: one study per dataset, four kinds.** In revision 14, one deposited study holds most or a large share of each clindamycin dataset's disagreements between the known-gene rule and the reported phenotype. The figures of `staphylococcus_aureus__clindamycin` and `campylobacter_coli__clindamycin` move when that study leaves (measured dependence), `enterococcus_faecium__clindamycin` is one study, `campylobacter_jejuni__clindamycin` and `streptococcus_agalactiae__clindamycin` cannot be scored without theirs, so their dependence was not measured (class balance), and `streptococcus_pneumoniae__clindamycin` shows no dependence under the plan's rule. [clindamycin-labels.md](clindamycin-labels.md) gives the counts, the refits and what each released clindamycin figure can be read as.

## Changes against the earlier runs

The scripts ran from outside the repository before they moved here. Two defects were fixed when they moved. Each changed only the numbers named here.

**The bootstrap interval's lower end.** The earlier script took the lower end at the order statistic floor(0.025 (N - 1)) and the upper end at round(0.975 (N - 1)). With 4000 resamples that left 99 resamples below the interval and 100 above it. Both ends now leave round(0.025 (N - 1)) resamples outside, 100 at each end.

Only lower ends moved, each by 0.0001 to 0.001: 15 intervals of revision 12 and 14 of revision 14. No point estimate, count or upper end changed.

**Constant calls of the known-gene rule.** `rule.calls_nothing_resistant` counted every entry with sensitivity 0, and `rule.calls_everything_resistant` every entry with specificity 0. Four entries are not constant calls. Three miss every resistant genome but call some susceptible genomes resistant, and one calls every susceptible genome resistant but misses one resistant genome.

The counts now need sensitivity 0 and specificity 1, or sensitivity 1 and specificity 0. In both releases 32 became 29 and 31 became 30.

`summary.json` is byte-identical to the earlier runs. The earlier per-species sort put a median gap of exactly 0.0 after any negative gap, and it now sorts by value. No species has a negative median gap, so no byte changed.

## Commands

Run these from the repository root, with `R` an unpacked release directory (the one that holds `index.json`) and `OUT` an output directory. They need Python 3.12 and its standard library only.

```sh
python3 -I scripts/release-summary/uncertainty.py  "$R/index.json" "$R/intervals" > "$OUT/uncertainty.json"
python3 -I scripts/release-summary/summary.py      "$R/index.json" "$R/intervals" > "$OUT/summary.json"
python3 -I scripts/release-summary/catalog.py      "$R/index.json" "$R/intervals" > "$OUT/catalog.json"
python3 -I scripts/release-summary/index_counts.py "$R/index.json" "$R/intervals" > "$OUT/index-counts.json"
python3 -I scripts/release-summary/guidance.py     "$R/index.json" "$R/intervals" > "$OUT/guidance.json"
python3 -I scripts/release-summary/path.py         "$R/index.json" "$R/intervals" > "$OUT/path.json"
python3 -I scripts/release-summary/compare.py A/uncertainty.json B/uncertainty.json
```

`reference/release-summary/README.md` gives the release assets, the input sha256 values and the output sha256 values. The tests run with `python3 -I -B -W error -m unittest discover -s tests/release_summary -t .`.
