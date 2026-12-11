# Cefepime surveillance evidence

Eight papers from four of six reporting projects name both the cefepime test and its interpretation rule for *E. coli*. Those projects supplied 312 of 395 archive records, including 196 of 279 earlier records and all 116 later ones. Project membership alone cannot establish which rule a lab used for a particular test.

## Cefepime methods

The archive count uses one unambiguous, lab-reported susceptible or resistant result per isolate and drug before GRM's species cap. The records are for *E. coli* and cefepime, grouped by collection year: 2016 through 2019 and 2020 through 2023. The six projects were found after selection; project membership was not an inclusion filter. The evidence column gives each paper's own cohort, which can differ from its archive count. [BV-BRC fields][archive]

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

<a id="assay-error-linkage"></a>

<details open>
<summary>Assays and model errors</summary>

The published aggregate tables identify zero of these 395 archive records as a specific GRM error linked to a verified assay and interpretation rule. This is a result about what the tables identify. The actual number of model errors among the six projects is unknown. Papers document assays and rules for projects contributing 312 records, and Rochester's workbook links nine earlier records to lab results. Rochester's paper names Vitek 2 and CLSI M100 edition 29. Those links do not identify which records were GRM errors. [Project evidence above](#cefepime-methods) [Rochester methods][rochester]

For *E. coli* cefepime, the random forest's first whole-study comparison (`plan=study-d0`, `learner=rf`) missed 61 of 211 resistant tests and called 69 of 913 susceptible tests resistant. The two denominators sum to 1,124 tests covering 29 recorded projects, with 77 tests lacking a project. The [fit table][fits] groups errors by dataset, model and draw; the [study-coverage table][studyData] does not assign those errors to the 395 archive records.

The model's first-public dates and the archive's collection years describe different events. The [date comparison below](#collection-and-entry-dates) leaves their overlap and elapsed collection-to-entry time unmeasured.

The [archive schema][archive] includes the isolate, drug, laboratory result, method, standard and standard year. GRM publishes method and standard totals across raw archive records. Its optional source files retain sets of methods, standards and years per isolate and drug, under a [rule that excludes them from publication](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/commit/efb56c2329ca711c48776b170a42ea5454d4c29d#diff-4acca81a6654ff7573d3ac1fa9704ddf785cb180aaee175d7a9b85e68d5415a8). None appears among the 575 entries in the [revision 14 file list][releaseFiles]. The missing comparison would need tested and misclassified counts for the same group, assay and rule edition under one model and draw, with linkage coverage stated. Project membership cannot supply that assignment.

</details>

<a id="collection-and-entry-dates"></a>

<details open>
<summary>Collection dates and reporting delay</summary>

The *E. coli*/cefepime [time-split row][timeData] has 118 tests from three studies whose genome records first became public in BV-BRC after 24 March 2019. The [method][timeMethod] uses entry into that database. The six-project audit instead counts 279 archive records from collection years 2016 through 2019 and 116 from 2020 through 2023. The published totals do not establish the overlap between the 118 tests and 116 later records, or elapsed collection-to-entry time in either group.

In a broader review of genome records, the [collection-text audit][dateAudit] reports that 84 of 1,145 year-month-like entries could still denote a range of years. That measures ambiguity in collection dates. It supplies no elapsed-time estimate. A delay estimate needs an aggregate built from matched collection and entry dates, with the matched count, eligible total and precision of each date.

As a separate surveillance example, [Enki et al. (2013)][enki] studied reports from England and Wales. Organism-specific median delays from specimen collection to reporting were typically 7 to 28 days. Batching of reports added variability to counts by report week. These are findings about that reporting system; they supply no delay estimate for GRM.

</details>

<a id="paired-laboratory-errors"></a>

<details open>
<summary>Paired laboratory results outside GRM</summary>

[Rhodes et al. (2014)][rhodes] compared Vitek 2 with an agar-dilution reference on the same 304 selected *E. coli* isolates classified as extended-spectrum beta-lactamase (ESBL) producers. They came from Northwestern Memorial Hospital, collected from January 2003 through July 2009. Under Table 1's historical CLSI categories, the reference classified 87 resistant, 157 susceptible and 60 intermediate.

| Reference class | Vitek 2 call | Count | Rate |
| --- | --- | ---: | ---: |
| Resistant | Susceptible | 20 of 87 | 23.0% |
| Susceptible | Resistant | 8 of 157 | 5.1% |

Each error rate uses its own reference-class denominator. The 60 reference-intermediate isolates are outside these two denominators. This is a comparison of two laboratory methods in a selected historical hospital cohort, outside GRM's six-project archive. These rates cannot stand in for GRM model errors or present-day laboratory performance.

</details>

<a id="interpretation-editions"></a>

<details open>
<summary>The same results under revised interpretation rules</summary>

[Hamada et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4400738/) compared the same 1,327 nonurine *E. coli* isolates under pre-2014 CLSI cefepime rules and the January 2014 revision. They came from 49 US hospitals between June 2013 and July 2014. [Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4400738/#F2) reports rounded shares per 100 isolates:

| Classification | Before revision | After revision |
| --- | ---: | ---: |
| Susceptible | 88 | 87 |
| Susceptible-dose-dependent | Category not yet defined | 1 |
| Resistant | 12 | 12 |

The figure shows no separate old intermediate share. Exact counts moving between categories need integer cells for each old/new classification pair. This outside study measures a change in interpretation rules, not a time trend or GRM model accuracy.

The generic Enterobacteriaceae row has no separate denominator and differs from the abstract's figures. The caption names the full 2,596-isolate collection without establishing that row's denominator. We therefore use only the species-specific result above. [Figure and caption](https://pmc.ncbi.nlm.nih.gov/articles/PMC4400738/#F2) [Abstract](https://pubmed.ncbi.nlm.nih.gov/25694527/)

</details>

<details open>
<summary>Archive extraction and lab linkage</summary>

The public records were retrieved on 10 December 2026, with results written at `2026-12-10T16:31:35Z`. Both [susceptibility records][archive] and [genome metadata][metadata] used `date_inserted <= 2026-11-05T19:09:59.999Z`. This is the archive insertion cutoff. It is separate from the December retrieval date and from the collection years used to form the two periods.

The decoded `genome_amr` query and paging controls were:

```text
and(eq(evidence,"Laboratory Method"),eq(antibiotic,cefepime),le(date_inserted,2026-11-05T19:09:59.999Z))
sort(+id)
limit(4000,offset)
```

Advance `offset` from zero in pages of 4,000 test rows. Reconcile the pages with `Content-Range` and check that test `id` values are unique. The extraction returned 18,560 cefepime test rows across all taxa.

1. Select candidate test rows if `taxon_id` is 562, `genome_name` starts with `Escherichia coli` without regard to case, or `genome_id` belongs to the [public release's E. coli/cefepime report][releaseReport]. This broad selection retained 6,478 test rows. The report's SHA-256 was `d127e4bf73a277012f27788984087ba697a2063105283ee8d66fc4382e0b5be4`.
2. Join genome metadata by `genome_id`, using the union of candidate and release genome IDs. Apply the same insertion cutoff to the metadata. The union contained 6,027 unique IDs; all 6,027 had metadata, with none missing.
3. For the final species filter, read `genome.species`, falling back to `genome.genome_name` when absent. Lowercase it, split on whitespace, and retain only records whose first two words are exactly `escherichia coli`.
4. Group the test rows by `genome_id` for this one drug. Trim and lowercase `resistant_phenotype`. Map `r` and `resistant` to R, and `s` and `susceptible` to S. Keep a genome only when exactly one of R or S is present. Exclude groups with both or neither. Other interpretations do not supply a class: an intermediate result alongside only R retains R, and alongside only S retains S.
5. Use only a four-digit `genome.collection_year`. Assign 2016 through 2019 inclusive to the earlier period and 2020 through 2023 inclusive to the later period. Count each retained genome once for cefepime, before the release species cap, and group by `bioproject_accession`.

The project counts above sum to 279 earlier and 116 later records. Their overlap with the capped public release is 277 earlier and 112 later records. Those overlap counts use a different denominator from this archive extraction.

A performing-lab link requires a named lab that performed susceptibility testing, plus a link from the archive record to the tested isolate and its cefepime result. [Rochester's paper][rochester] names UR Medicine Central Laboratory Clinical Microbiology. Trim leading and trailing whitespace from Excel cell text before comparing keys or interpretations. In the [workbook][rochesterTable], the nine earlier records' BioSamples match column C of the `Accession` sheet; columns A and B match the strain and project. The strain then matches column B of the `Antibiogram` sheet, and the cefepime interpretation in column Y agrees with the archive. The workbook's SHA-256 is `98b8e584856baca4593686731e4ed2dab1d3b2bcc205e092ab0b2b6ddf98ef29`.

[Portugal's Table S2][ptRoster] matches 51 later isolate IDs but supplies neither a per-entry cefepime result nor a performing-lab link. Collection centers, submitters and unique local isolate codes cannot establish which lab performed the test. The verified links therefore remain 9 of 279 earlier and 0 of 116 later records. Zero means no link was established by the checked sources; the actual overlap of performing labs remains unknown.

</details>

<details open>
<summary>Published error comparisons</summary>

The [refit diagnostic][diagnostic] selected dataset and model pairs whose lineage score fell below the AMRFinderPlus reference program. Of those pairs, 54 also have [study-split counts][fits]. The flag here means that `cause` in the [diagnostic table][flags] includes `absent`: no feature matched the reference program's training calls at the diagnostic's 0.95 agreement threshold in the folds assigned that cause. It does not measure lab-method quality.

Six combinations of species and model include both flagged and unflagged pairs. Together they account for 23 of the 54 pairs. Within each combination, pool flagged pairs separately from unflagged pairs for each draw and each split. In each pool, divide false resistance calls by the number of susceptible tests and misses by the number of resistant tests. For each rate, subtract the matched-shuffle rate from the whole-study rate. Compare the change for flagged pairs with the change for unflagged pairs in the same draw.

Each of the six combinations reuses its tests across five draws, giving 30 comparisons. The false-resistance rate rose more for flagged pairs than for unflagged pairs in 21 of the 30 comparisons. The miss rate rose more for flagged pairs in 6 of the 30.

Of the remaining 31 pairs, 12 had more misses on every draw and 9 had more false calls on every draw. One pair had both. All 54 pairs were selected using earlier results, so this comparison does not independently validate the flag.

On the first draw, the random forest made 134 false calls under the shuffle and 318 under whole-study testing on the same 2,056 susceptible tests across five flagged *E. coli* drugs. That is a net difference of 184 errors. Amikacin was the only unflagged drug in that group. Both splits made zero errors on its 1,095 susceptible tests. Drug datasets can share genomes. [Public fit totals][fits]

<a id="time-study-coverage"></a>

All five models missed 17 to 83 more of 1,729 resistant tests across 24 datasets with earlier-only training. Both arms excluded the test studies and matched class sizes. The coverage sensitivity removes rows with `studies_with_a_tested_genome == 1` from [the dataset table][timeData]: *E. coli* ceftazidime, *E. coli* sulfamethoxazole/trimethoprim, and *S. enterica* streptomycin. Match the retained dataset IDs to [the fit table][timeFits] and sum `fn` by `learner` and `arm`, comparing earlier-only `past` with mixed-date `study-out`.

This leaves 21 datasets and 1,644 resistant observations per model. The extra misses under `past` are CART 82, GBT 36, lasso 18, random forest 52, and SCM 50. The direction therefore persists without the three single-study datasets. This is a sensitivity of aggregate errors, not independent replication or exact paired changes. Dates mark first public deposit. [Time comparison][time]

These results describe errors in the existing evaluations. The [paired time-split counts](public-health-evaluation.md#surv-q03-time-split-errors) also show how many false calls and misses changed in each direction for the random forest. A verified gain requires a candidate to improve on the release on the same reserved tests under an agreed rule. GRM's literature review links Hu and colleagues' evaluation of splits across 78 species and drug datasets. The public-health catalog connects split choice and lab coverage to different decisions. [Literature review][review] [Hu et al.][hu] [Repeat-lab question in the evaluation catalog][catalog]

</details>

<details open>
<summary>Search record, 10 December 2026</summary>

Europe PMC exact-phrase queries and hits were `"PRJNA510429"` (2), `"PRJNA522294"` (1), `"PRJNA530794"` (1), `"PRJEB54735"` (6), `"PRJNA278886"` (7) and `"PRJNA384104"` (0). The roster lookups `DOI:"10.3389/fmicb.2020.01747"` and `EXT_ID:30312830 AND SRC:MED` each returned one citation. [Project query][europe] [Case query][twIndex]

Combining the six accessions with `AND (cefepime OR FEP) AND (CLSI OR EUCAST OR "disk diffusion" OR Vitek)` returned eight hits. Five Portuguese reports and the St. Louis paper documented both the assay and rule. Boston documented the assay. One hit concerned a different organism. The broader accession and citation searches also recovered Pakistan and Rochester. [Exact drug and method query][methodsQuery]

Eligible sources were linked primary papers or supplements reporting cefepime testing in *E. coli*. We checked `cefepime`, `FEP`, assay names, `CLSI`, `M100`, `EUCAST` and `ECOFF` in methods, references and supplements. Only a rule attributed to the applicable assay or panel counted. The Portuguese veterinary paper and supplement omitted cefepime. [Veterinary case][dog]

</details>

[archive]: https://www.bv-brc.org/api/doc/genome_amr
[metadata]: https://www.bv-brc.org/api/doc/genome
[releaseReport]: https://genomicresistance.com/data/datasets/escherichia_coli__cefepime.json
[rochester]: https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2020.01747/full
[rhodes]: https://pmc.ncbi.nlm.nih.gov/articles/PMC4068587/#T1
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
[studyData]: ../../reference/study-split/datasets.tsv
[releaseFiles]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/releases/download/data-rev14-274-20261112/rev14-274-20261112.sha256
[time]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/docs/time-split.md
[timeFits]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/time-split/fits.tsv
[timeData]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/time-split/datasets.tsv
[timeMethod]: ../time-split.md#method
[dateAudit]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/commit/53c4387c39118187791c64c1d5ad5596599e8f6e#diff-4acca81a6654ff7573d3ac1fa9704ddf785cb180aaee175d7a9b85e68d5415a8R148
[enki]: https://wwwnc.cdc.gov/eid/article/19/1/12-0493_article
[review]: https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/docs/research/genotype-to-phenotype.md#model-comparison
[hu]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11070729/
[catalog]: public-health-evaluation.md#surv-q02-repeat-labs
[europe]: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22PRJEB54735%22&format=json&pageSize=20
[dog]: https://pmc.ncbi.nlm.nih.gov/articles/PMC12388685/
[methodsQuery]: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=(%22PRJNA510429%22+OR+%22PRJNA522294%22+OR+%22PRJNA530794%22+OR+%22PRJEB54735%22+OR+%22PRJNA278886%22+OR+%22PRJNA384104%22)+AND+(cefepime+OR+FEP)+AND+(CLSI+OR+EUCAST+OR+%22disk+diffusion%22+OR+Vitek)&format=json&pageSize=25
