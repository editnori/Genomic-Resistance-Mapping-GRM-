# Stage 3 of the revision 15 candidate

Stage 3 stays out of the revision 15 candidate. On 242 species and antibiotic datasets in 21 species, the number of datasets where the candidate found fewer resistant observations than the revision 14 learner rose from 16 to 45. The plan required that count to stay level or fall.

Stage 3 added a model using the AMRFinderPlus program's recorded calls to the candidate evaluated on the release's lineage folds. The decision compared the candidate with and without stage 3 on the same observations. Balanced accuracy is the mean of sensitivity and specificity. Sensitivity is the share of resistant observations called resistant. The release learner supplies the reference count within each dataset.

| Prespecified condition | Without stage 3 | With stage 3 | Result |
|---|---:|---:|---|
| More datasets gain at least 0.02 in balanced accuracy than lose at least 0.02, with a one-sided exact sign-test p below 0.05 | Reference | 32 gains, 14 losses, p = 0.005676 | Pass |
| Number of datasets with sensitivity below 0.50 stays level or falls | 17 of 242 | 13 of 242 | Pass |
| Median balanced accuracy stays level or rises | 0.8958 | 0.8988 | Pass |
| Number of datasets finding fewer resistant observations than the release learner stays level or falls | 16 of 242 | 45 of 242 | Fail |

Across the same 81,900 resistant observations, the candidate found 71,545 without stage 3 and 71,918 with it. An isolate tested for multiple drugs contributes once to each drug dataset. The pooled gain of 373 coexisted with 29 more datasets falling below their release learner's resistant count. The fourth condition concerns that dataset count. The comparison used the 242 of 268 candidate datasets with a stage 3 run.

The secondary reading excluded observations with an intermediate record in the affected datasets. It had usable stage 3 results on 228 datasets. The number finding fewer resistant observations than their release learner rose from 15 to 41. The primary reading determined the decision. [Aggregate counts for both readings](../reference/stage3-decision/decision.tsv)
