# v17 raw-read concordance audit and opt-in data-hygiene guards

A concise zero-ID research note summarizing the 12-cohort retrospective raw-read concordance audit (~700 QC-passing public surveillance isolates across five bacterial species) and the resulting opt-in v17 Rust and Python data-hygiene guardrails.

This note changes no Revision 14 default, report, schema, or published figure. `EVALUATION_REVISION` remains `14` and `REPORT_SCHEMA` remains `2`. All v17 Rust guards are strictly opt-in, so unflagged `grm` invocations stay byte-for-byte identical to Revision 14.

## Evidence tier and epistemic boundary

Following the four-tier boundary defined in [v16-algorithms.md](../v16-algorithms.md):

- **Tier 1 (Software and synthetic-fixture verification):** The opt-in v17 Rust guards in `src/mic_forensics.rs` and `src/surveillance_pipeline.rs` and the offline Python CLI + unit suite in `scripts/rawread-triage/` are verified deterministically on synthetic fixtures with zero network or external binary dependencies.
- **Tier 3 (Retrospective observational concordance audit):** The 12-cohort raw-read audit and 3 deep-forensics follow-ups below are retrospective diagnostic analyses of public surveillance records. They characterize recurring assembly, catalog, ratio/unit, and study-confounding failure modes; they do not establish prospective clinical accuracy, regulatory clearance, or experimental causality (Tier 4).

## 12-cohort raw-read concordance audit summary

Each cohort audited high-MIC isolates that lacked class-matched calls in standard assembly-based AMRFinderPlus tables against matched susceptible controls under strict Benjamini-Hochberg multiplicity control (`BH FDR < 0.05`), reverse-control null rate calibration, and lineage/study matching. No BioSample, SRA/ENA run, or BioProject identifiers are reported here.

| # | Species and antibiotic | QC pass (cases vs controls) | Primary retrospective finding (`BH FDR < 0.05` + biological audit) | Discrepancy bucket |
| --- | --- | --- | --- | --- |
| 1 | *E. coli* gentamicin (Sensititre) | 30 vs 30 (deep follow-up: 25 vs 25) | Uncapped follow-up found 2/25 trace `aac(3)-VIa` (8.5% to 15.6% relative depth) and 23/25 truly zero reads; 49.2% of cases came from one poultry study vs canine controls; initial chromosomal hit dropped out of genome-wide significance (`p = 0.026` amidst 278 reverse nulls). | Trace plasmid loss + host/study skew |
| 2 | *S. enterica* gentamicin (Sensititre) | 30 vs 30 (deep follow-up: 25 vs 25) | 3/30 (initial) and 1/25 (follow-up) carried dropped `aac`/`aph`/`aadA1`; matching within a shared surveillance study collapsed 100% of initial chromosomal hits (`0/0` genome-wide `FDR < 0.05`); 24/25 had truly zero target reads. | Dropped plasmid (10%) + pre-WGS plasmid loss or study linkage |
| 3 | *C. jejuni* azithromycin | 30 vs 30 | 28/30 (93.3%) carried unflagged multi-copy `23S rRNA A2075G` (28 vs 0, `FDR = 0.0`) across 28 lineages alongside `cmeB` efflux enrichment. | Catalog / multi-copy rRNA gap |
| 4 | *C. coli* azithromycin (Sensititre) | 28 vs 30 | 27/28 (96.4%; 25/25 of `>64 mg/L`) carried unflagged `23S rRNA A2080G` (equivalent to `A2075G`, 27 vs 0, `FDR = 0.0`) across 28 lineages with 0/0 genome-wide false positives. | Catalog / multi-copy rRNA gap |
| 5 | *E. coli* TMP-SMX (`UNKNOWN` method) | 30 vs 30 (deep follow-up: 25 vs 25) | 94.7% (126/133) of the pool came from one hospital study (ExPEC B2 skew); initial pass found 6/30 full dropped `dfrA17`/`sul1`/`sul2`; uncapped follow-up found 14/25 (56%) trace `sul2` (2% to 8% relative depth, 0/25 controls) plus 21/25 (84%) full-depth `qacE` integron scars; all 333 initial chromosomal hits collapsed (`p = 0.80` to `1.00`) inside a shared study. | Trace plasmid loss or heteroresistance (index-hopping check needed) + single-study/clade skew |
| 6 | *S. pneumoniae* TMP-SMX (Sensititre) | 30 vs 30 | 30/30 (100%) across 30 unrelated lineages carried `folA I100L` (25 vs 0, `FDR = 0.0`), `folP` in-frame 3 to 6 bp insertions at codons 67 to 75 (24 vs 2, `FDR = 0.0`), and `folP A199E` (27 vs 1, `FDR = 0.0`). | Catalog point and in-frame indel gap |
| 7 | *S. sonnei* ciprofloxacin | 30 vs 30 | 30/30 (100%) carried a dropped `qnrB` plasmid (30 vs 1, `FDR = 0.0`, 5.44x copy number, 17,673 blind unmapped `qnrB` 21-mers). | Small-plasmid assembly dropout |
| 8 | *S. enterica* TMP-SMX | 24 vs 30 | 0/24 dropped `dfr`/`sul` at standard depth; initial `16S T997A/T998A` hits were spurious serovar polymorphisms (143 to 281 reverse-control nulls) for a non-ribosomal drug class. | Unresolved / serovar noise |
| 9 | *C. jejuni* ciprofloxacin | 23 vs 28 | 0/23 high-AF `gyrA T86I`; 0/0 genome-wide `FDR < 0.05` across all four blind scans. | Residual (possible sub-threshold heteroresistance or MIC mislabeling) |
| 10 | *C. jejuni* tetracycline | 30 vs 27 | 1/30 dropped `tet(O)` (0.39x copy number); 31/49 in the pool sat at CLSI-susceptible `1.0 mg/L`; 191 naive hits were clade housekeeping markers (`p_collapsed = 0.08` to `0.50`); high-MIC isolates (`>= 64 mg/L`) are consistent with pre-WGS `pTet` plasmid loss. | Borderline MIC clade + pre-WGS plasmid loss |
| 11 | *S. pneumoniae* tetracycline | 28 vs 30 | 0/28 dropped `tet(M)`/`tet(O)`; genome-wide hits matched the reverse-control null rate (1 forward vs 1 reverse; 252 vs 429 k-mers). | Unresolved / null-matched |
| 12 | *E. coli* TMP-SMX (Sensititre) | 29 vs 30 | 6/29 (21%) carried dropped `dfrA16` at 0.3x copy number (partial plasmid loss below assembly threshold); remaining chromosomal alleles reflected ExPEC B2/D phylogroup enrichment (2,369 genome-wide alleles). | Partial plasmid loss (0.3x CN) + phylogroup bias |

## Opt-in v17 engineering guardrails implemented

Four recurring artifact patterns from the audit are encoded as opt-in guards with offline unit tests:

1. **TMP-SMX 1:19 ratio/unit mix detector (`src/mic_forensics.rs`, `scripts/rawread-triage/`):** Flags trimethoprim-sulfamethoxazole cohorts that mix trimethoprim-component MICs (`<= 4 mg/L`) with combined-ratio MICs (`>= 64 mg/L`), or that mark high-MIC records (`>= 64 mg/L`) clinically susceptible (`S`), emitting structured diagnostics rather than silently pooling scales.
2. **Single-study concentration and host-imbalance guard (`src/mic_forensics.rs`, `scripts/rawread-triage/`):** Computes top-1 study case concentration, case-control shared-study overlap, and host-distribution total variation distance (TVD), emitting structured warnings when a single study supplies `>= 75%` of cases, `< 20%` of cases share a study with susceptible controls, or host TVD reaches `>= 0.50`.
3. **Two-tier raw-read plasmid triage and drug-gated rRNA calling (`src/surveillance_pipeline.rs`, `scripts/rawread-triage/`):**
   - Separates `ConfirmedDroppedPlasmid` (coverage breadth `>= 0.85` and relative depth `>= 0.25` of chromosomal median; eligible for hard rescue) from `TracePlasmidReviewFlag` (breadth `0.10..0.85` or relative depth `0.02..0.25`, annotated with integron-scar co-occurrence such as `qacE`/`intI1`), routing trace hits to index-hopping and plasmid-loss review rather than hard binary label flips.
   - Restricts low-AF multi-copy rRNA calls (`AF >= 0.15`) strictly to drugs explicitly mapped to known ribosomal target coordinate ranges (such as macrolide `23S` domain V), rejecting all rRNA attribution for non-ribosomal drug classes.
4. **Modular offline triage CLI and zero-ID export sanitizer (`scripts/rawread-triage/`):** Packages the two-tier plasmid classifier, drug-gated rRNA filter, in-frame coding indel detector (supporting `+`/`-` strands and explicit codon windows such as `folP` codons 67 to 75), exact Fisher + Benjamini-Hochberg FDR + reverse-control null calibration (`FDR >= 0.05` or null-inflated scans never mark hits explained), and fail-closed zero-ID export sanitization stripping or rejecting BioSample, SRA/ENA, BioProject, assembly, and portal genome IDs.

## Open verification items before any release-gate change

- Audit same-sequencing-run susceptible controls from single-study hospital cohorts to separate true 2% to 8% plasmid loss / heteroresistance from Illumina index hopping.
- Evaluate end-to-end integration of verified catalog and raw-read rules under a predeclared real-cohort unseen-lineage benchmark against Revision 14 before making any release-gate accuracy claim.
