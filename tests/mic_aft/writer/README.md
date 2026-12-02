# MIC writer files

SYNTHETIC. `grm`'s MIC writer wrote every file here on a made-up cohort: 150 genomes in 30 lineages, 135 with an MIC, in the made-up dataset `fixture__drug_a`, with made-up program tables and a made-up version text. No real genome, gene or breakpoint table went into them.

`tests/mic_aft/test_writer.py` scores them with `scripts/mic-aft/score.py`. The Rust test `the_committed_mic_writer_files_hold_every_key_path_the_writer_writes` in `src/analysis.rs` writes them again and fails when a key path differs. A key the writer renames, adds or drops in these 3 results then fails a test on the day it changes. A key that none of the 3 results holds fails no test, such as one of the 6 per-arm `*_unavailable` keys written only when an arm cannot fit, or a screen `fallback` key.

| File | Holds |
|---|---|
| `expect.tsv` | The 3 rows the scorer checks. |
| `results/lineage/fixture__drug_a.lineage-s42.mic.json` | The lineage plan at seed 42, with all 8 fitted arms. |
| `results/lineage/fixture__drug_a.lineage-s43.mic.json` | The same plan at seed 43. |
| `results/study/fixture__drug_a.study-whole.mic.json` | A fold file of 5 test folds. The last holds 10 genomes, 9 with an MIC, so `folds.tsv` blanks each figure over it. |
| `release/datasets/fixture__drug_a.json` | The release report of the same inputs and settings, cut to `id` and the 3 keys the scorer reads: `input_fingerprint`, `eval_config` and `mic.n`. |

The results come from the library calls `grm learn --exp-mic` makes, at test settings of 4 trees and 5 boosting rounds. The command has no flag for either and runs at 200 trees and 400 rounds.

## Rewrite

When the Rust test fails because the writer changed, write the files again and copy them over:

```
GRM_MIC_WRITER_FILES=<new directory> cargo test --release --locked write_mic_writer_files_for_the_scorer_test -- --ignored
rm -r tests/mic_aft/writer/expect.tsv tests/mic_aft/writer/results tests/mic_aft/writer/release
cp -r <new directory>/files/. tests/mic_aft/writer/
```

Then set the 4 key path counts in the Rust test to the new files' counts, and run both tests. The `seconds` field of each result changes with every run.
