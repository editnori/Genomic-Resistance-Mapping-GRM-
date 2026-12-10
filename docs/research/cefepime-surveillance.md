# Cefepime surveillance evidence

Eight papers from four of six reporting projects name both the cefepime test and its interpretation rule for *E. coli*. Those projects supplied 312 of 395 archive records, including 196 of 279 earlier records and all 116 later ones. Project membership alone cannot establish which rule a lab used for a particular test.

## Cefepime methods

The archive count uses one unambiguous, lab-reported susceptible or resistant result per isolate and drug before GRM's species cap. The records are for *E. coli* and cefepime in the six listed projects, grouped by collection year: 2016 through 2019 and 2020 through 2023. The evidence column gives each paper's own cohort, which can differ from its archive count. [BV-BRC fields][archive]

| Reporting project | 2016-2019 | 2020-2023 | Cefepime evidence |
|---|---:|---:|---|
| Rochester, PRJNA510429 | 9 | 0 | Vitek 2 and CLSI M100, 29th edition (2019), in 89 clinical isolates. [Methods][rochester] |
| Pakistan poultry, PRJNA522294 | 90 | 0 | Kirby-Bauer disk diffusion in 92 isolates. The panel cites CLSI M100 edition 29 and VET01 edition 5. The methods also cite a 2018 disk-testing standard. [Paper and Table S3][pakistan] |
| St. Louis, PRJNA530794 | 81 | 0 | Kirby-Bauer disk diffusion and CLSI M100-S25 (2015) in 109 isolates across three species. [Methods and Data Set S1][stlouis] |
| Portugal, PRJEB54735 | 16 | 116 | Five reports used disk diffusion. Two wildlife studies used EUCAST epidemiological cutoffs and cited v12.0 (2022). They tested 85 and 54 *E. coli* isolates. [Wildlife centers][portugal] [Free-living birds][birds] |
| Boston area, PRJNA278886 | 82 | 0 | Table 2 labels cefepime disk diffusion in five selected isolates. The paper assigns CLSI M100-S25 (2015) and S26 (2016) to Vitek 2 concentration tests. The disk rule is unspecified. [Table 2 and methods][boston] |
| Taiwan, PRJNA384104 | 1 | 0 | The public case citation names neither assay nor rule. The indexed full text requires a subscription. [Case citation][twIndex] |

The Portuguese pork study used EUCAST epidemiological cutoffs for 139 isolates and cited v13.1 (2023). Alentejo cheese used epidemiological cutoffs for 55 isolates. Beira Baixa cheese cited breakpoint tables for 91 isolates. The cheese papers give EUCAST access dates in 2022 and 2024, respectively, without an edition. [Pork][pork] [Alentejo][alentejo] [Beira Baixa][beira]

An epidemiological cutoff marks results outside the usual bacterial range. A clinical breakpoint addresses expected treatment response. Rochester's antibiogram matched both the BioSample and cefepime result for 9 earlier records, linking them to the testing lab. Portugal's wildlife roster linked 51 later records to isolates and supplied no cefepime results per entry. Lab coverage was 9 of 279 and 0 of 116. Per-test assay and edition coverage, and the change within the same labs under one clinical rule, remain unknown. [EUCAST definitions][eucast] [Rochester workbook][rochesterTable] [Portuguese Table S2][ptRoster] [WHO surveillance manual][who]

<details open>
<summary>Published error comparisons</summary>

The [refit diagnostic][diagnostic] selected dataset and model pairs whose lineage score fell below the AMRFinderPlus reference program. Of those pairs, 54 also have [study-split counts][fits]. The flag here means that `cause` in the [diagnostic table][flags] includes `absent`: no feature matched the reference program's training calls at the diagnostic's 0.95 agreement threshold in the folds assigned that cause. It does not measure lab-method quality.

Of the 54 pairs, 23 belong to six species and model groups that contain both flagged and unflagged pairs. For each draw, pool each group's false calls and susceptible totals to calculate its false-resistance rate; use misses and resistant totals for its miss rate. Compare each rate's change from matched shuffles to whole-study testing. The flagged group's rate worsened more in 21 of 30 comparisons for false resistance and in 6 for misses. These six groups each reuse their tests for five draws. Of the other 31 pairs, 12 had more misses on every draw, 9 had more false calls every time and 1 had both. These groups were selected from earlier results; this comparison does not independently validate the flag.

On the first draw, the random forest made 134 false calls under the shuffle and 318 under whole-study testing on the same 2,056 susceptible tests across five flagged *E. coli* drugs. That is a net difference of 184 errors. Both splits made zero errors on 1,095 susceptible amikacin tests, the sole comparison drug. Drug datasets can share genomes. [Public fit totals][fits]

All five models missed 17 to 83 more of 1,729 resistant tests across 24 datasets with earlier-only training. Both arms excluded the test studies and matched class sizes. Removing three datasets tested in one study left 18 to 82 extra misses among 1,644 resistant tests. Dates mark first public deposit. [Time comparison][time] [Fit counts][timeFits] [Study counts][timeData]

These results describe errors in the existing evaluations. They use published per-arm totals, which leave changes to individual calls unresolved. A verified gain requires a candidate to improve on the release on the same reserved tests under an agreed rule. GRM's literature review links Hu and colleagues' evaluation of splits across 78 species and drug datasets. The public-health catalog connects split choice and lab coverage to different decisions. [Literature review][review] [Hu et al.][hu] [Repeat-lab question in the evaluation catalog][catalog]

</details>

<details open>
<summary>Search record, 10 December 2026</summary>

Europe PMC exact-phrase queries and hits were `"PRJNA510429"` (2), `"PRJNA522294"` (1), `"PRJNA530794"` (1), `"PRJEB54735"` (6), `"PRJNA278886"` (7) and `"PRJNA384104"` (0). The roster lookups `DOI:"10.3389/fmicb.2020.01747"` and `EXT_ID:30312830 AND SRC:MED` each returned one citation. [Project query][europe] [Case query][twIndex]

Combining the six accessions with `AND (cefepime OR FEP) AND (CLSI OR EUCAST OR "disk diffusion" OR Vitek)` returned eight hits. Five Portuguese reports and the St. Louis paper documented both the assay and rule. Boston documented the assay. One hit concerned a different organism. The broader accession and citation searches also recovered Pakistan and Rochester. [Exact drug and method query][methodsQuery]

Eligible sources were linked primary papers or supplements reporting cefepime testing in *E. coli*. We checked `cefepime`, `FEP`, assay names, `CLSI`, `M100`, `EUCAST` and `ECOFF` in methods, references and supplements. Only a rule attributed to the applicable assay or panel counted. The Portuguese veterinary paper and supplement omitted cefepime. [Veterinary case][dog]

</details>

[archive]: https://www.bv-brc.org/api/doc/genome_amr
[rochester]: https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2020.01747/full
[pakistan]: https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2019.03052/full
[stlouis]: https://pmc.ncbi.nlm.nih.gov/articles/PMC6712402/
[portugal]: https://pmc.ncbi.nlm.nih.gov/articles/PMC9694878/
[birds]: https://pmc.ncbi.nlm.nih.gov/articles/PMC9819048/
[boston]: https://pmc.ncbi.nlm.nih.gov/articles/PMC6355588/
[twIndex]: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A30312830%20AND%20SRC%3AMED&format=json&resultType=core
[pork]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11505151/
[alentejo]: https://pmc.ncbi.nlm.nih.gov/articles/PMC9964920/
[beira]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11153484/
[eucast]: https://www.eucast.org/fileadmin/src/media/PDFs/EUCAST_files/Breakpoint_tables/v_12.0_Breakpoint_Tables.pdf
[rochesterTable]: https://pmc-oa-opendata.s3.amazonaws.com/PMC7406970.1/Data_Sheet_1.XLSX
[ptRoster]: https://pmc-oa-opendata.s3.amazonaws.com/PMC9694878.1/microorganisms-10-02132-s001.zip
[who]: https://www.who.int/publications/i/item/9789240076600
[diagnostic]: ../refit-result.md
[flags]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/refit-result/page-d0-datasets.tsv
[fits]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/study-split/fits.tsv
[time]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/docs/time-split.md
[timeFits]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/time-split/fits.tsv
[timeData]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/time-split/datasets.tsv
[review]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/docs/research/genotype-to-phenotype.md#model-comparison
[hu]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11070729/
[catalog]: public-health-evaluation.md#surv-q02-repeat-labs
[europe]: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22PRJEB54735%22&format=json&pageSize=20
[dog]: https://pmc.ncbi.nlm.nih.gov/articles/PMC12388685/
[methodsQuery]: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=(%22PRJNA510429%22+OR+%22PRJNA522294%22+OR+%22PRJNA530794%22+OR+%22PRJEB54735%22+OR+%22PRJNA278886%22+OR+%22PRJNA384104%22)+AND+(cefepime+OR+FEP)+AND+(CLSI+OR+EUCAST+OR+%22disk+diffusion%22+OR+Vitek)&format=json&pageSize=25
