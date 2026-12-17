# GRM v17 Raw-Read Triage & Data-Hygiene CLI

Modular, pure-Python (standard library only) diagnostic-QA classification library and offline CLI for the GRM v17 raw-read and study-hygiene guards.

## Architecture

- `rawread_triage/classify.py`: Deterministic pure-Python classifiers separated from network/subprocess I/O:
  - Two-tier raw-read plasmid classification (`confirmed_dropped_plasmid` vs `trace_plasmid_review_flag` with integron-scar annotations vs `absent`).
  - Drug-gated multi-copy rRNA target range filtering (`AF >= 0.15`, ribosomal drugs only).
  - In-frame coding indel detection helper (`detect_coding_indels`, supporting `+`/`-` strands and explicit codon windows such as `folP` codons 67-75).
  - TMP-SMX 1:19 ratio/unit mix detector and single-study/host concentration guard.
- `rawread_triage/stats.py`: Exact one-sided Fisher's test (`math.comb`), Benjamini-Hochberg FDR, and symmetric reverse-control null calibration (`FDR < 0.05` strictly enforced before marking any feature explained).
- `rawread_triage/sanitize.py`: Zero-ID export sanitization and fail-closed verification blocking BioSample, SRA/ENA, BioProject, assembly, and genome IDs from public JSON and Markdown outputs.
- `rawread_triage/cli.py` and `triage_cli.py`: Offline CLI (`classify-plasmids`, `filter-rrna`, `detect-indels`, `audit-cohort`, `sanitize`).

## Running Offline Unit Tests

```bash
python3 -I -B -W error -m unittest discover -s scripts/rawread-triage/tests -v
```
