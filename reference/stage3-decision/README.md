# Stage 3 decision record

`decision.tsv` holds the aggregate primary and secondary readings reported on 10 December 2026. `coverage.tsv` records the primary comparison's availability exclusions: 242 evaluated datasets and 26 excluded datasets make 268 candidate datasets. These counts describe the existing run; they are not a new experiment.

The original plan was dated 9 December 2026. Its decision section required all four conditions shown in [the result page](../../docs/stage3-result.md). The project record says the conditions were fixed before any stage 3 figure existed. It also says stage 3 was designed after earlier candidate figures had been read, so this comparison is exploratory.

The original plan covered 243 datasets. A coverage amendment dated 10 December 2026 excluded one dataset with incomplete stored program calls and changed the decision population to 242. The two species without a program organism option were already excluded. The project record places that amendment before the stage 3 figures were read. A later amendment addressed candidate construction; it did not change the four decision conditions.

| Source | SHA-256 |
|---|---|
| Original plan | ed4800972889953d2ec65c9c417b1675eb9a909958f1f591ab124c748cfa4ba7 |
| Plan with coverage amendment | 73a5b6efaee50858b6761bc3300bff4d53d4940653d6337c744fc0ffef072ab8 |
| Plan with second amendment | 637ef42634eabe67f6ee7fa9b1d9a5331fdce0036485a1029dc9ceebaae0be9d |
| Aggregate source summary | f0ad17d14098be35c0e80e83e35b6727a91ffc398d6ea377fe6ad205a9096af0 |
| Source dataset table | 33863c14f87ae9f991325f6cbc569edfe19e2b3c3a92d3da86c61c159fc124ed |

Those source files, the full candidate construction and the scoring implementation are not included here. The public files therefore cannot independently establish the recorded plan timing, reconstruct each dataset's result, identify which datasets crossed the reference count, or reproduce the comparison. The hashes identify the source records; they do not supply their contents. Coverage reasons are transcribed from the project record. Genomic inputs were not read again to verify them for this publication.

The sign-test p values can be recomputed from the published gain and loss counts. The source summary and dataset table were checked against each other before the aggregate rows were published. Neither check establishes independence between drug datasets that share genomes or species, or clinical validity.
