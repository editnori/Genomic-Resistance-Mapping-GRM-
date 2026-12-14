# Lab records zero-ID reference archive (`cd2b0862`)

Committed zero-ID aggregate files behind [docs/lab-records-result.md](../../docs/lab-records-result.md). Every file in this folder contains zero isolate IDs, zero sample accessions, and zero local file paths.

## Build provenance (one clean run of `main`)

- **Commit:** `cd2b08627a07c6c9088aebf18886e0c65a22b0ce`
- **Tree:** `4997c40583de5dc02d41bb1ecc4e7c8bf2ee21c4`
- **Source export:** `git archive cd2b08627a07c6c9088aebf18886e0c65a22b0ce`
- **Build command:** `cargo build --release --locked --bin grm --example v16-bench`
- **Binary SHA-256 (bit-for-bit identical across both build hosts):**
  - `grm`: `3abcdbb3a799ab29d8eee811f188030a489f42d4b8265a43ce0c705c23dedf77`
  - `v16-bench`: `10768e27e736e7a307bd7068fec54b4fc6dd631d5829abcb7c222a058e2bd720`

## Runner commands

1. **CRyPTIC *Mycobacterium tuberculosis* (`13` drugs x 5-fold CV and Lineage 4 holdout):**
   - `v16-bench run --bundle <DRUG_DIR> --fold-col fold --seed 42 --arms rev14,staged_resid,burden,delta_mic,tobit,bundle --out-dir <OUT_DIR>/cv5_<DRUG>`
   - `v16-bench run --bundle <DRUG_DIR> --fold-col l4_holdout_fold --test-fold 1 --seed 42 --arms rev14,staged_resid,burden,delta_mic,tobit,bundle --out-dir <OUT_DIR>/l4_<DRUG>`
   - `grm mic-audit --input <UKMYC_INH_TSV> --compare-input <REUSE_INH_TSV> --out <OUT_DIR>/mic_audit/mtb_inh_mic_audit.json`
   - Redaction note: at `cd2b0862`, `grm mic-audit` does not expose a CLI redaction flag. `mtb_inh_mic_audit_zero_id.json` was produced from `mtb_inh_mic_audit.json` in a post-processing script by emptying `collapsed_i_to_r_sample_ids`, `collapsed_i_to_s_sample_ids`, and any `affected_sample_ids` arrays and setting `summary.ids_redacted = true` (matching the `ForensicsReport::redacted_aggregate(0)` data layout).
2. **GPS *Streptococcus pneumoniae* co-trimoxazole (`8,225` harmonized + `234` WGS k31 + South Africa within-country Etest vs. broth dilution):**
   - `v16-bench run --bundle <SPN_8225_DIR> --fold-col fold --seed 42 --arms rev14,staged_resid,burden,delta_mic,tobit,bundle --out-dir <OUT_DIR>/spn_gps_8225`
   - `v16-bench run --bundle <SPN_234_DIR> --fold-col fold --seed 42 --arms rev14,staged_resid,burden,delta_mic,tobit,bundle --out-dir <OUT_DIR>/spn_234_wgs_k31`
   - `v16-bench run --bundle <SA_WITHIN_DIR> --fold-col fold --seed 42 --arms tobit --out-dir <OUT_DIR>/sa_within_<variant>`
   - `grm mic-audit --input <GPS_RAW_COT_TSV> --out <OUT_DIR>/spn_raw_mic_audit.json` (aggregated into `spn_gps_aggregate_audit_zero_id.json` with all sample IDs stripped and no small-cell count cut).
3. **Raw public table counts (`lab-records-counts.json`):**
   - `python3 scripts/lab-records/lab_records_counts.py --gps <gps_monocle_published_isolates.csv.gz> --ukmyc <UKMYC_PHENOTYPES.csv.gz> --reuse <CRyPTIC_reuse_table_20240917.csv.gz> --samples <SAMPLES.csv.gz> --sites <SITES.csv.gz> --effects <EFFECTS.parquet> --bvbrc-amr <genome_amr.jsonl> --out reference/lab-records/lab-records-counts.json` (the full invocation is in `lab_records_counts.py`'s docstring; `--effects` requires `pyarrow`; committed byte-for-byte with LF line endings, SHA-256 `582bd5615fdbe0a742b567a097cd47ce20ce480a8ccdb3009b998d8344ea0c95`).

**Generator availability note:** Only `scripts/lab-records/lab_records_counts.py` (which produces `lab-records-counts.json`) is committed in this repository. The external cohort-bundle export scripts and the aggregation/redaction scripts that generated `cd2b0862_lab_variance_zero_id.json`, `spn_gps_aggregate_audit_zero_id.json`, `mtb_cryptic_aggregate_audit_zero_id.json`, `mtb_inh_mic_audit_zero_id.json`, and `spn_south_africa_within_summary.json` are not in this repository.

## Input files (name, bytes, SHA-256)

| Source key | File name | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| `gps` | `gps_monocle_published_isolates.csv.gz` | 2,928,376 | `7aedfca36a5b7805789271360192dbc1cb7d840bf1f6c3b23e2da6213a733aaf` |
| `ukmyc` | `UKMYC_PHENOTYPES.csv.gz` | 4,029,662 | `c03b0d6ce7f9b97b9942ca341729ece4fbf3a5fad5b3596806d7f7a1f3ac0bc0` |
| `reuse` | `CRyPTIC_reuse_table_20240917.csv.gz` | 542,303 | `538f13b14b2d58c548c1523b869d60213f41d86bbbdf1eda84ee7a530557f4dd` |
| `samples` | `SAMPLES.csv.gz` | 250,429 | `9958f419edeb334381726ba183dffbb3bf9aa07202a3df21780c343e20ce90d9` |
| `sites` | `SITES.csv.gz` | 1,315 | `3662b88d6467b6931562fd22b86dda13d178eb02a4faba6ade739323eca378ca` |
| `effects` | `EFFECTS.parquet` | 5,871,434 | `23fd3f06fa2b6783bc76c720c8897493fb3901294d54c3c950178d7b8d0d266c` |
| `bvbrc_amr` | `genome_amr.jsonl` (fetched 5 Nov 2026; 1,285,111 rows) | 618,757,363 | `99f109bb37534c854d9faad78ffc24bae3a8c14702cdec9c8ccf910311fa653d` |

## Files in this folder

- `cd2b0862_lab_variance_zero_id.json`: Five-fold and Lineage 4 CRyPTIC TB + GPS pneumococcus crossed random-effects Tobit (`v16_tobit_re`) full-precision mean variance shares, named quality-grade left-over spreads (`HIGH`, `MEDIUM`, `LOW`, `BROTH DILUTION`, `ETEST`), convergence counts, flagged collinear-marker fold counts, site/lineage compaction metadata, `n_mic_tested` counts (where `n_mic_exact + n_mic_at_most + n_mic_above = n_mic_tested`), and redacted `mic-audit` totals (no accuracy columns).
- `lab-records-counts.json`: Raw-table counts for GPS co-trimoxazole, CRyPTIC reading grades, isoniazid table comparison, per-well delamanid counts by plate design and lab, and BV-BRC vs. CRyPTIC delamanid cross-check.
- `mtb_cryptic_aggregate_audit_zero_id.json`: Zero-ID CRyPTIC TB aggregate audit by reader grade, lab, plate design, and isoniazid table comparison.
- `mtb_inh_mic_audit_zero_id.json`: Redacted (`ids_redacted: true`) `grm mic-audit` output for CRyPTIC isoniazid (`673` `I` to `R` collapses, zero isolate IDs).
- `spn_gps_aggregate_audit_zero_id.json`: Zero-ID `grm mic-audit` output for GPS co-trimoxazole across all `54` country-by-method strata with no small-cell suppression.
- `spn_south_africa_within_summary.json`: Within-country South Africa Etest vs. broth dilution `v16_tobit_re` fold summaries.
- `provenance_mtb.json` & `provenance_spn.json`: Build provenance and binary SHA-256 digests from both run hosts.
- `SHA256SUMS`: SHA-256 checksums for every JSON file and README in this folder (verified locally with `(cd reference/lab-records && sha256sum -c SHA256SUMS)`; not currently run in GitHub CI).
