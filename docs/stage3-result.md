# Stage 3 of the revision 15 candidate

Stage 3 stays out of the revision 15 candidate. On 242 species and antibiotic datasets in 21 species, the number of datasets where the candidate found fewer resistant observations than the release's best learner rose from 16 to 45. The decision rule required that count to stay level or fall.

Revision 15 is a proposed update to the revision 14 models. Stage 3 added a model using the AMRFinderPlus program's recorded calls to that candidate. The comparison used the release's lineage folds and the same observations with and without stage 3. The reference for resistant counts is the release's best learner of each dataset: the revision 14 learner selected by its random-split balanced accuracy, as described in [the release's learner choice](served-pick-result.md). Balanced accuracy is the mean of sensitivity and specificity. Sensitivity is the share of resistant observations called resistant.

The project record dates these four conditions to 9 December 2026, before stage 3's results were read. Stage 3 was designed after earlier candidate results had been seen, so this is an exploratory comparison. The full plan, candidate construction and per-dataset results are not included in the public record. [Source records and coverage](../reference/stage3-decision/README.md) identify what is available and what cannot be independently checked from these aggregates.

| Condition | Observed | Result |
|---|---|---|
| More datasets gain at least 0.02 in balanced accuracy than lose at least 0.02, with a one-sided exact sign-test p below 0.05 | 32 gains, 14 losses, p = 0.005676 | Pass |
| Number of datasets with sensitivity below 0.50 stays level or falls | 17 of 242 without stage 3; 13 of 242 with stage 3 | Pass |
| Median balanced accuracy stays level or rises | 0.8958 without stage 3; 0.8988 with stage 3 | Pass |
| Number of datasets finding fewer resistant observations than the release's best learner stays level or falls | 16 of 242 without stage 3; 45 of 242 with stage 3 | Fail |

Across the same 81,900 resistant observations, the candidate found 71,545 without stage 3 and 71,918 with it. An isolate tested for multiple drugs contributes once to each drug dataset. The pooled gain was 373. The count of datasets below the release's best learner rose by 29 net, from 16 to 45. The fourth condition concerns that dataset count.

The counts of 16 and 45 each compare a candidate with the release's best learner. They do not count datasets that worsened directly from the candidate without stage 3 to the candidate with it. These totals alone cannot identify how many datasets newly fell below the release's best learner or matched or exceeded its count again.

The comparison used 242 of 268 candidate datasets. The 26 without a stage 3 result comprise 22 *M. tuberculosis* and 3 *S. haemolyticus* datasets without a program organism option, and *S. aureus* rifampin, whose stored program calls were incomplete. Input availability determined these exclusions. [Coverage counts](../reference/stage3-decision/coverage.tsv)

All four conditions had to pass. The positive pooled count and the three passing conditions do not override the failed fourth condition. This result applies to the evaluated datasets. Drug datasets can share genomes and species, so the dataset-level sign test does not provide independent replication across datasets. This retrospective comparison does not establish performance on independent future samples or in a clinical lab.

The secondary reading excluded observations flagged by an intermediate lab record. It had usable stage 3 results on 228 datasets. The public aggregates do not name which datasets contained those records or account for each dataset without a usable secondary score. The number of datasets finding fewer resistant observations than the release's best learner rose from 15 of 228 to 41 of 228. The primary reading determined the decision. [Aggregate counts for both readings](../reference/stage3-decision/decision.tsv)
