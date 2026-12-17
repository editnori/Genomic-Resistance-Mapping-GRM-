# Public-health evaluation catalog

GRM's public time-split record shows 608 missed resistant observations with earlier-only training and 556 with mixed-date training, on the same 1,729 resistant observations. That is a net difference of 52 misses. The [paired counts](#surv-q03-time-split-errors) show that mixed-date training corrected 139 misses and introduced 87. The worked example below rebuilds the two arm totals from the [committed table](../../reference/time-split/fits.tsv).

This catalog connects eleven evaluation methods to four questions about prediction errors and surveillance coverage. It distinguishes published observations from proposed comparisons. It adds no experiment or claim of improved clinical performance. For completed work beyond these questions, use the [research and result index](../INDEX.md).

## Methods

The method IDs identify entries in this catalog. A method's use in a publication does not establish a result for GRM.

| ID | Method | Measure and evidence |
| --- | --- | --- |
| SURV-T01 | Whole-study holdout | Compare calls when every genome from a test study is excluded from training. GRM's [study-split evaluation](../study-split.md) uses BioProjects as approximate studies; they do not establish performing-lab identity. |
| SURV-T02 | Fold-size and class matching | Compare the study split with random folds that copy its sizes and resistant counts. This controls those two properties, while study and lineage can remain related. GRM reports this comparison in the [same study-split record](../../reference/study-split/README.md). |
| SURV-T03 | First-public-date drift contrast | Compare earlier-only and mixed-date training on the same later observations. GRM's [time-split evaluation](../time-split.md) uses first appearance in BV-BRC, which is not the specimen collection date. |
| SURV-T04 | Performing-lab coverage | Count susceptibility records linked to the performing lab, over all eligible records per period. [WHO GLASS](https://www.who.int/data/gho/data/themes/topics/global-antimicrobial-resistance-surveillance-system-glass/national-antimicrobial-resistance-amr-surveillance-systems-capacity) distinguishes surveillance sites from testing labs. A sequencing centre or BioProject alone cannot supply this link. |
| SURV-T05 | Direct standardization across repeat labs | Compare observed resistance within the same verified labs, using their first-period shares of tested observations as fixed weights in both periods. This proposed lab comparison applies the [direct-standardization principle](https://www.cdc.gov/nchs/hus/sources-definitions/age-adjustment.htm). |
| SURV-T06 | Paired call discordance | Count errors by both arms, only the first, only the second, or neither on the same observations. These cells distinguish changes that separate totals cannot. [McNemar's original paper](https://doi.org/10.1007/BF02295996) concerns correlated proportions. |
| SURV-T07 | Same-lineage candidate comparison | Compare a candidate and the current release on identical test lineages and observations, counting new resistant-case misses separately from recoveries. [Hu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11070729/) demonstrate the use of distinct evaluation partitions. |
| SURV-T08 | [Adjustment for selective verification](#surv-t08-selective-verification) | Weight verified outcomes by the inverse chance of receiving a reference result within each group. For [Q02](#surv-q02-repeat-labs), this requires evidence about eligibility, selection and completion. The Zimbabwe example shows why grouping by one screening result can be insufficient. |
| SURV-T09 | [Positive predictive value across clinics](#surv-t09-confirmation-across-clinics) | Apply one clinic's sensitivity and specificity to a second clinic's disease prevalence, then check the calculated confirmation rate against outcomes measured there. For [Q04](#surv-q04-candidate-comparison), this needs independent clinical outcomes. |
| SURV-T10 | [Fixed-rule net benefit](#surv-t10-fixed-rule-net-benefit) | Value correct action flags and charge for unnecessary actions on the same observations. Compare fixed rules with acting on all or none, using an explicit common cost. The [Q03](#surv-q03-time-split-errors) example prices hypothetical laboratory reviews without changing the classification cutoff. |
| SURV-T11 | [Recall including unanswered tests](#surv-t11-unanswered-tests) | Count detections among all eligible reference-positive cases, including those without an answer from the test being evaluated. Report recall among classified cases separately. For [Q04](#surv-q04-candidate-comparison), distinguish an unanswered test from a missing reference result or absent drug coverage. |

The CDC source describes age standardization, not a validation of the proposed lab comparison. Patient mix and testing can still change within a lab. Hu et al.'s results belong to their study. Descriptive paired counts alone do not justify a significance test when observations share studies or genomes.

### Reporting comparisons

[TRIPOD+AI (items 12e, 21 and 23a)](https://www.tripod-statement.org/wp-content/uploads/2024/04/TRIPODAI-Supplement.pdf) asks authors to explain comparison measures and criteria for better performance, state each analysis's sample size and outcome-event count, and report performance estimates with confidence intervals, including for key subgroups. [TRIPOD-Cluster (items 8f, 13a and 13b)](https://www.tripod-statement.org/wp-content/uploads/2020/03/TRIPOD_CLUSTER-EE.pdf#page=6) asks how variation across clusters was assessed and for overall and cluster-specific performance with uncertainty.

A GRM species-and-drug dataset can span several studies; its error rate does not describe one hospital. For each observed class, GRM asks for four counts: both models correct, both wrong, only the first wrong, and only the second wrong. This is GRM's reporting choice; neither checklist explicitly requests those four cells.

[Vali et al., Tables 4 and 5](https://onlinelibrary.wiley.com/doi/full/10.1002/jrsm.1469), illustrate this cross-classification: only 9 of 90 paired diagnostic studies supplied enough data for it. Separate arm totals give bounds on these cells, as in the time-split example below. The [study comparison](#surv-q01-study-errors) now reports the observed cells for six datasets. The [candidate comparison](#surv-q04-candidate-comparison) reports all four cells from matched development observations. Those feasible bounds have no confidence level; confidence intervals address sampling uncertainty.

### Reader map

Use these links to find what each result counts and what information is still missing.

| Finding | Counted unit | Public result | Missing input |
| --- | --- | --- | --- |
| [Missing test results](#istanbul-missing-results), [Q02](#surv-q02-repeat-labs) | Outside GRM, one *E. coli* urine isolate per child's hospitalization in Istanbul: 101 eligible isolates in 2019-2020 and 143 in 2024-2025. | Missing-outcome bounds cover the eligible cohorts. The confidence interval addresses sampling uncertainty among only the 12 earlier and 41 later tested isolates. | Results under the same interpretation rule for the 89 earlier and 102 later isolates without cefepime results. |
| [Score calibration](#score-calibration), [Q03](#surv-q03-time-split-errors) and [Q01](#surv-q01-study-errors) | Genome-and-drug observations in a score band. | For earlier-only *K. pneumoniae* tigecycline, the group with a score at or below 0.0001 contains one resistant lab result; its total is bounded at 4 to 55 observations. | Across the full score range: band limits, test counts, resistant counts and sums of original scores, per dataset, arm and draw. |
| [Confirmed resistant calls](#confirmed-resistant-calls), [susceptible calls](#confirmed-susceptible-calls), [Q03](#surv-q03-time-split-errors) | Genome-and-drug observations called resistant at or above 0.5, or susceptible below 0.5, separately in each arm. Recall uses all 1,729 lab-resistant observations. | Resistant labels match 1,121 of 1,330 earlier-only calls and 1,173 of 1,331 mixed-date calls. Two earlier-only datasets have no resistant calls and no measured confirmation percentage. | For another population: totals and lab-label counts in each call group. |
| [Candidate errors](#surv-q04-candidate-comparison) and [changes by dataset](#paired-errors-by-dataset), Q04 | One genome and drug, scored by both versions on the same development fold. | Across 242 datasets the candidate corrected 2,873 resistant misses and introduced 438. It also corrected 1,489 false resistance calls and introduced 1,790. | The reserved release evaluation. |

## Questions

An observed error is a call that disagrees with a recorded laboratory label on a stated observation set. A proposed comparison specifies what must be compared but supplies no result by itself. A demonstrated gain requires a measured improvement for a named comparison under its stated outcome and uncertainty rules. A favourable pooled count alone does not establish that gain.

### SURV-Q01: Study errors

Did the whole-study and matched random splits wrongly call the same susceptible *E. coli* observations resistant? This uses SURV-T01, SURV-T02 and SURV-T06.

Evidence state: paired errors measured for the random forest on six *E. coli* drug datasets in five draws. Each row counts the same lab-susceptible observations under whole-study folds and a matched random split. A resistant call on one of these observations is a false alarm. [Download all 30 paired rows](../../reference/study-split-paired-errors/counts.tsv)

For ampicillin/sulbactam in draw 0, both splits falsely called 11 of the 141 susceptible observations resistant. The study split alone made 97 false calls, the matched split alone made four, and both correctly called the remaining 29 susceptible. That gives 108 false calls under the study split and 15 under the matched split. The net increase of 93 includes errors that changed in both directions.

The four cells in each row sum to the susceptible denominator and reproduce both [published false-call totals](../../reference/study-split/fits.tsv). Those totals determine the paired cells in nine of the 30 rows. Matching the saved calls on the same observations resolves the other 21. The five draws reuse observations and a genome can contribute under several drugs. A shared study key is needed to count study coverage.

In general, for A false calls under study testing, B under matched testing, and the same N susceptible observations, the shared-error count lies from `max(0, A + B - N)` to `min(A, B)`. Subtract that shared count from A and B to obtain newly false and corrected calls. This bound uses only the published margins.

GRM [kept genomes from each archive project together](../study-split.md#folds), joining projects linked by recorded copy groups. The first random-forest comparison covered amikacin, ampicillin/sulbactam, aztreonam, cefazolin, cefepime and nitrofurantoin. Under study folds versus matched shuffles, 183 of 184 net extra false resistance calls were on tests with a BioProject ID. Of the 3,151 susceptible drug tests, 2,982 had an ID. [Public subset counts](../../reference/study-split/subsets.tsv).

For ampicillin/sulbactam, false calls on the 126 susceptible tests with an ID rose from 13 to 108. That increase of 95 exceeds the largest project's 83 genomes, so at least two archive projects contributed to the net increase. They could belong to the same study. [Project sizes](../../reference/study-split/datasets.tsv).

<a id="study-project-five-draws"></a>

Across draws 0 to 4, the [public subset counts](../../reference/study-split/subsets.tsv) give 155 to 186 net extra false resistance calls under study folds versus matched random folds among the same 2,982 susceptible observations with a BioProject ID. For the 126 ampicillin/sulbactam observations with an ID, the increase ranges from 87 to 95. The increase exceeds the largest project's 83 genomes in every draw, so at least two archive projects contributed in each draw.

The five draws rearrange the same 3,151 susceptible genome-and-drug observations. The 169 observations without an ID add one net false call in draw 0 and partly offset the increase in each other draw; both subsets sum to the [full fit counts](../../reference/study-split/fits.tsv). These are repeated assignments of the same observations, and two archive projects can belong to one study. The tables do not name the contributing projects.

<a id="promis-paired-outcomes"></a>

<details open>
<summary>PROMIS paired clinical outcomes</summary>

The [2018 PROMIS report](https://repository.icr.ac.uk/server/api/core/bitstreams/16c3a885-d869-4b2c-a066-dc4632f94907/content#page=55) compared multiparametric MRI with standard ultrasound-guided biopsy using template-mapping biopsy as the reference. The analysis included 576 of 740 enrolled men who completed all three tests. MRI scores of 3 to 5 were positive. Reference-positive meant a Gleason score of at least 4+3 or a cancer-core length of at least 6 mm; reference-negative included men with no cancer or with cancer meeting neither criterion.

Each cell counts men. The middle columns count errors MRI corrected or introduced relative to standard biopsy; correctness means agreement with the reference.

| Reference | Both correct | MRI corrected | MRI introduced | Both wrong | Men |
| --- | ---: | ---: | ---: | ---: | ---: |
| Positive | 105 | 108 | 6 | 11 | 230 |
| Negative | 138 | 3 | 195 | 10 | 346 |

These cells derive from [Table 9](https://repository.icr.ac.uk/server/api/core/bitstreams/16c3a885-d869-4b2c-a066-dc4632f94907/content#page=58), [Table 11](https://repository.icr.ac.uk/server/api/core/bitstreams/16c3a885-d869-4b2c-a066-dc4632f94907/content#page=60) and [Figure 44's observed biopsy counts without MRI guidance](https://repository.icr.ac.uk/server/api/core/bitstreams/16c3a885-d869-4b2c-a066-dc4632f94907/content#page=166), and reproduce [Table 46](https://repository.icr.ac.uk/server/api/core/bitstreams/16c3a885-d869-4b2c-a066-dc4632f94907/content#page=162).

Standard biopsy versus MRI gives 119 versus 17 misses and 13 versus 205 false positives. The 102 fewer misses include 108 corrections and 6 new misses; the 192 more false positives include 195 new errors and 3 corrections. Marginal totals alone do not supply these directional counts. The [GRM study-split comparison](#surv-q01-study-errors) applies the same four-cell accounting to false resistance calls.

</details>

### SURV-Q02: Repeat labs

Did observed *E. coli* resistance to cefepime change within the same performing labs? This uses SURV-T04 and SURV-T05.

Evidence state: proposed comparison; no matched-lab result supplied here. The [GLASS manual](https://www.who.int/publications/i/item/9789240076600) supplies surveillance guidance. An answer needs verified lab identities in both collection periods, compatible counting and interpretation rules, resistant and susceptible counts, and linkage coverage. Keep the same labs and fixed weights in both periods. The result would describe those labs; population representativeness needs separate evidence.

See [SURV-T08: selective verification](#surv-t08-selective-verification) for the evidence an adjustment for missing reference results would require in the repeat-lab comparison.

The [cefepime paper evidence](cefepime-surveillance.md) documents assays and interpretation rules for reporting projects. It does not establish a performing lab in both periods, so the matched-lab comparison remains proposed. Its [assay-to-error check](cefepime-surveillance.md#assay-error-linkage) also explains why the published tables cannot identify which archive records were model errors under a verified assay and rule.

<a id="continuous-reporting-labs"></a>

<details open>
<summary>Continuous reporting in European surveillance</summary>

Four comparisons from three overlapping European Antimicrobial Resistance Surveillance Network (EARS-Net) reports keep the same trend direction when restricted to labs that reported throughout. Each full series includes its continuous subset. The magnitude changes, and the *E. coli* decline is smaller in the continuous-lab series.

The first two rows pool bloodstream infections. The two ECDC rows use country-population weights for resistance percentages among invasive isolates from blood or cerebrospinal fluid. Entries are later-minus-earlier changes in resistance percentage, in pp.

| Resistance | Period | All labs | Continuous labs |
| --- | --- | ---: | ---: |
| [S. aureus, meticillin](https://pmc.ncbi.nlm.nih.gov/articles/PMC8603406/) | 2005 to 2018 | -10.3 | -13.1 |
| [Acinetobacter spp., carbapenems](https://pmc.ncbi.nlm.nih.gov/articles/PMC9673235/) | 2018-2019 to 2020-2021 | +12.4 | +17.4 |
| K. pneumoniae, carbapenems (ECDC) | 2017 to 2021 | +3.6 | +5.6 |
| E. coli, third-generation cephalosporins (ECDC) | 2017 to 2021 | -1.8 | -1.2 |

The paper rows use their main tables; the *Acinetobacter* percentages pool resistant and tested counts within each two-year period before division. ECDC supplies [Table 3b for all labs](https://www.ecdc.europa.eu/sites/default/files/documents/AER-EARS-Net-2021_2022-final.pdf#page=15) and [Table 3c for continuous labs](https://www.ecdc.europa.eu/sites/default/files/documents/AER-EARS-Net-2021_2022-final.pdf#page=17). Its *E. coli* drug group comprises cefotaxime, ceftriaxone and ceftazidime.

In the *Acinetobacter* report, 255 labs form a fixed set: each reported at least one blood isolate with a carbapenem susceptibility result every year from 2017 through 2021. An average of 826 labs reported each year across the full series. This comparison covers 28 countries, excluding France and the United Kingdom.

Testing, patient mix and each lab's share of observations can still change within a fixed lab set. These comparisons do not isolate the effect of lab participation alone. GRM's cefepime question still requires verified labs in both periods and fixed first-period lab weights; it remains proposed. These external surveillance trends supply no GRM model-performance result.

</details>

<a id="repeat-cultures"></a>

<details open>
<summary>Repeat urine cultures in children</summary>

[Baris Cetinkaya et al.](https://www.mdpi.com/2079-6382/15/12/1233) compared all positive urine cultures with each child's first positive culture across January 2023 to December 2025 at a hospital in Bandirma, Turkey. The cohort had 443 cultures from 305 children in inpatient and outpatient care. The first culture could grow another organism: only 193 first cultures grew *E. coli*, compared with 285 among all cultures. A later *E. coli* culture was excluded from the first-culture analysis if that child's first culture grew another organism.

Each fraction below counts resistant *E. coli* results among isolates with a recorded result for that drug. The study grouped results marked susceptible at increased exposure with susceptible results and excluded missing results for these two drugs. Changes are all-culture minus first-culture percentages, calculated before rounding, in pp.

| Drug | First cultures | All cultures | Change |
| --- | ---: | ---: | ---: |
| Ceftriaxone | 55/148 | 85/215 | +2.4 |
| Nitrofurantoin | 9/180 | 12/263 | -0.4 |

[Supplementary Tables S1 and S2](https://www.mdpi.com/article/10.3390/antibiotics15121233/s1) supply the first-culture counts; main Tables 4 and 5 reproduce the all-culture counts by year and care setting. These overlapping counts do not identify new infections or how many children acquired resistance. GRM's [public genome-by-drug counts](cefepime-surveillance.md) cannot identify each patient's first culture.

</details>

<details open>
<summary>Istanbul example outside GRM</summary>

A [separate hospital study](https://www.mdpi.com/2079-6382/15/10/1031) reports cefepime results from children under five hospitalized with a first urinary tract infection. Kartal Dr. Lütfi Kırdar City Hospital's laboratory in Istanbul used Kirby-Bauer disk diffusion and EUCAST clinical breakpoints version 9.0 in both periods, with I results grouped as susceptible (Methods 4.1 and 4.3).

| Period | Resistant/tested | Tested/all E. coli |
| --- | ---: | ---: |
| January 2019 to December 2020 | 2/12 | 12/101 |
| January 2024 to December 2025 | 16/41 | 41/143 |

Tables 1 and 4 supply these counts; [supplementary Table S2](https://www.mdpi.com/article/10.3390/antibiotics15101031/s1) addresses testing coverage. Table 4 reports a later-minus-earlier difference of +22.4 pp, with a Newcombe 95% confidence interval from -8.8 to +41.7 pp, crossing zero. Testing was selective, and original zone diameters and individual quality-control results were unavailable. The comparison describes tested isolates; it does not establish a population resistance trend.

<a id="istanbul-missing-results"></a>

The study counted one index urine culture per hospitalization. Using [Table 1](https://www.mdpi.com/2079-6382/15/10/1031#antibiotics-15-01031-t001) and [Table 4](https://www.mdpi.com/2079-6382/15/10/1031#antibiotics-15-01031-t004), keeping the reported results fixed and allowing each missing cefepime result to be resistant or susceptible gives these limits across all eligible *E. coli* isolates:

| Period | Missing results | Possible resistant | Cohort share |
| --- | ---: | ---: | ---: |
| 2019-2020 | 89 | 2 to 91 of 101 | 2.0% to 90.1% |
| 2024-2025 | 102 | 16 to 118 of 143 | 11.2% to 82.5% |

Across all 101 earlier and 143 later isolates, the change in resistance from the earlier to the later period can range from -78.9 to +80.5 pp. The largest fall assigns all missing earlier results to resistant and all missing later results to susceptible; reversing those assignments gives the largest rise. These [selection bounds](https://www.irp.wisc.edu/publications/dps/pdfs/dp87388.pdf#page=6) vary the missing outcomes. The reported confidence interval above addresses sampling uncertainty among tested isolates. The direction across all eligible isolates remains unknown.

For these cohorts, if at most 9 of the 89 earlier untested isolates were resistant, the later full-cohort rate must be higher, whatever the 102 missing later results. If at least 82 of the 89 were resistant, it must be lower. With 10 to 81 resistant, either direction remains possible and later outcomes matter too. Completing only the later group cannot settle the direction while all earlier missing outcomes remain unknown.

This external example belongs to none of GRM's six reporting projects. GRM's 279/116 archive comparison remains unresolved, and the Istanbul results establish no GRM release gain.

</details>

<a id="kenya-reference-sampling"></a>

<details open>
<summary>Sampling for reference tests in Kenya</summary>

Using samples collected in October 2013, [Shah et al.](https://d-nb.info/1278756582/34#page=3) drew a random sample separately in three areas of western Kenya from participants whose rapid malaria test was negative. Counts below are people; completed means an individual PCR reference result was available. The [sampling supplement](https://static-content.springer.com/esm/art%3A10.1186%2Fs12936-022-04323-2/MediaObjects/12936_2022_4323_MOESM1_ESM.docx) gives eligible totals, and the paper's Methods and [Table 1](https://d-nb.info/1278756582/34#page=5) give selection and result counts.

| Area | Eligible | Selected | Completed | Positive |
| --- | ---: | ---: | ---: | ---: |
| Asembo | 3,207 | 1,925 | 1,735 | 189 |
| Gem | 6,680 | 2,228 | 2,145 | 303 |
| Karemo | 3,552 | 825 | 790 | 145 |
| Total | 13,439 | 4,978 | 4,670 | 637 |

Of the 4,978 selected participants, 308 had no reference result; their outcomes remain unknown. Weighting each area's positive/completed fraction by its share of the 13,439 eligible participants gives 14.4721%, reported as 14.5%. This estimate assumes participants with completed results represent other eligible participants within each area.

An analogous estimate for Istanbul would need known selection probabilities, selected and completed counts, and comparable resistant outcomes for its missing-result groups. Kenya's estimate applies only to its rapid-test-negative cohort and does not narrow the [Istanbul bounds](#istanbul-missing-results).

</details>

<a id="surv-t08-selective-verification"></a>

<details open>
<summary>Selective-verification adjustment in Zimbabwe and Canada</summary>

[Gaffikin et al.](https://pubmed.ncbi.nlm.nih.gov/18827042/) reanalysed a Zimbabwe clinic study of women aged 25 to 55. The reference outcome was a high-grade cervical lesion or cancer, assessed by colposcopy with biopsy when indicated. Sensitivity counts positive screens among reference-positive women; specificity counts negative screens among reference-negative women.

| Cohort and analysis | Sensitivity | Specificity |
| --- | ---: | ---: |
| Phase I, verified | 272/415 = 0.66 | 392/1,169 = 0.34 |
| Phase I, weighted estimate | 0.20 | 0.80 |
| Phase II, verified | 158/206 = 0.77 | 1,233/1,924 = 0.64 |

[Trial Table 1](https://we.riseup.net/assets/360062/visual%2Binspection%2Bof%2Bcervix%2Bwith%2Bacetic%2Bacid.pdf#page=44) supplies the observed counts. Phase I verified 1,049 of 1,762 positive visual screens and 535 of 6,969 negative screens. Weights of 1,762/1,049 and 6,969/535 reproduce the reported adjusted estimates. Phase II is a separate cohort: 2,130 of 2,203 enrolled women had both results; 17 more had a reference result without a visual result.

The [phase I plan](https://we.riseup.net/assets/360062/visual%2Binspection%2Bof%2Bcervix%2Bwith%2Bacetic%2Bacid.pdf#page=42) called for referral of every positive and every tenth negative visual screen, plus recall after an abnormal Pap result. Actual numbers selected through each route are not given in the cited table or abstract. Among negative visual screens, 254 of 715 Pap-positive women were verified, versus 255 of 5,967 Pap-negative women. This undermines treating verified women as representative based on visual status alone. The weighting calculation changes the estimated accuracy of the same screening test.

<a id="canada-verification-attendance"></a>

The [Canadian trial by Mayrand et al.](https://www.isdmguatemala.org/wp-content/uploads/2019/08/Human-Papillomavirus-DNA-versus-Papanicolaou-Screening-Tests-for-Cervical-Cancer.pdf#page=5) included an arm assigned human papillomavirus (HPV) testing first. Of its 4,600 women with negative HPV and Pap screens, 664 were randomly invited for colposcopy and 339 attended. Reproducing the weighting uses 4,600/339 for this group, based on completed verification.

The [adjusted HPV sensitivity was 94.6%](https://www.isdmguatemala.org/wp-content/uploads/2019/08/Human-Papillomavirus-DNA-versus-Papanicolaou-Screening-Tests-for-Cervical-Cancer.pdf#page=7) under the conservative definition of high-grade cervical precancer or cancer confirmed at treatment. The [method](https://www.isdmguatemala.org/wp-content/uploads/2019/08/Human-Papillomavirus-DNA-versus-Papanicolaou-Screening-Tests-for-Cervical-Cancer.pdf#page=3) assumes equal disease rates among attendees and nonattendees within each pair of screen results. Random invitation alone does not establish that assumption. This Canadian estimate does not narrow the [Istanbul bounds](#istanbul-missing-results).

For [Q02](#surv-q02-repeat-labs), adjustment needs eligibility rules and counts of eligible, selected and verified observations within each group and period, selection and completion probabilities, and comparable outcome counts. Every group needs a nonzero chance of verification and a defensible assumption that verified observations represent others in that group. [Istanbul](#istanbul-missing-results) lacks these ingredients for a defensible adjustment; its bounds and evidence state remain unchanged.

</details>

<a id="bucharest"></a>

<details open>
<summary>Routine testing in Bucharest</summary>

The [study at Prof. Dr. Constantin Angelescu Hospital](https://www.mdpi.com/2076-0817/14/9/927) reports cefepime on a consistent Vitek 2 Compact panel for enrolled inpatient *E. coli* isolates. Table 3 supplies the resistant counts and section 3.4 the annual isolate totals:

| Year | Resistant/enrolled isolates | Calculated resistance rate |
| --- | ---: | ---: |
| 2019 | 36 of 332 | 10.84% |
| 2023 | 9 of 252 | 3.57% |

Enrollment required a susceptibility result. These denominators count enrolled isolates, not all hospital patients. They include urine and other specimens; the urine-only cefepime denominator is unknown.

All enrolled, tested isolates enter the annual totals. The [methods and Table 3](https://www.mdpi.com/2076-0817/14/9/927#pathogens-14-00927-t003) give no separate intermediate or susceptible-dose-dependent counts and do not describe how those categories were coded for the resistance table. The paper gives the number tested and the number resistant. Without counts for those middle categories, we cannot tell how many isolates tested susceptible.

The paper cites CLSI criteria without identifying the local edition. [CLSI's breakpoint history](https://clsi.org/media/p3wpuzuh/2023_june_ast_meeting_agenda_summary_minutes.pdf#page=56) dates the cefepime Enterobacterales revision to 2014, before both years. That history does not establish the hospital's edition or adoption of that revision.

This independent clinical observation belongs to none of GRM's six projects. It supplies no evidence about model performance or a GRM release gain.

</details>

<details open>
<summary>Granada near match and focused-search limits</summary>

Granada is a near match with verified yearly rates and unverified yearly counts. The Microbiology Laboratory at Hospital Universitario Virgen de las Nieves used MicroScan in 2021 and 2022. It reported 12.74 resistant results per 100 cefepime tests in 2021 and 11.21 per 100 in 2022 for *E. coli*. The paper used each year's EUCAST rules. The applicable [version 11.0](https://www.eucast.org/fileadmin/eucast/pdf/Document_Archive/bacteria/breakpoint_tables/v_11.0_Breakpoint_Tables.pdf) and [version 12.0](https://www.eucast.org/fileadmin/eucast/pdf/Document_Archive/bacteria/breakpoint_tables/v_12.0_Breakpoint_Tables.pdf) share the same cefepime MIC resistance cutoff for Enterobacterales. [Study methods and Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13529408/)

Table 2's 17,603 isolates cover all five years, 2021 through 2025. That total cannot supply either year's cefepime-tested denominator. The [official Table S1 download](https://pmc.ncbi.nlm.nih.gov/articles/instance/13529408/bin/APM-134-0-s001.docx) returned a download challenge on 10 December 2026; the resistant and tested counts remain unverified. The paper also records new referrals from two primary care areas in January 2023 and a switch to Vitek in 2025. Granada therefore stays a near match, separate from both Istanbul and GRM's six-project archive comparison.

Two other focused-search reports lack two dated cefepime counts: [Mexico City's La Raza study](https://www.mdpi.com/2076-2607/14/9/1946) compares adult inpatients and outpatients within calendar 2023, while the [South Korean veterinary study](https://www.mdpi.com/2306-7381/13/1/70) pools 11 *E. coli* isolates from hospitalized dogs across 2022 through 2024. The latter's Table 2 gives 18.2% cefepime resistance, corresponding to 2 of 11 over the combined period. Neither supplies the requested comparison between periods. This focused check is not a systematic review.

</details>

### SURV-Q03: Time-split errors

Which later resistant observations did earlier-only training miss that mixed-date training caught, and which went the other way? This uses SURV-T03 and SURV-T06.

Evidence state: paired errors measured for the random forest on all 3,390 later genome-and-drug observations. Both arms exclude the test studies. The earlier-only arm trains on earlier records, and the mixed-date arm trains on earlier and later records. Each row below compares their calls on the same observations against the recorded lab class. A correction means only the earlier-only arm was wrong. A new error means only the mixed-date arm was wrong. [Download the 48 dataset-and-class rows](../../reference/time-split-paired-errors/counts.tsv)

| Lab class | Both correct | Corrected | New errors | Both wrong | Observations |
| --- | ---: | ---: | ---: | ---: | ---: |
| Resistant | 1,034 | 139 | 87 | 469 | 1,729 |
| Susceptible | 1,410 | 93 | 42 | 116 | 1,661 |

Mixed-date training corrected 139 misses and introduced 87, giving 52 fewer misses overall. It corrected 93 false resistance calls and introduced 42, giving 51 fewer false calls. These counts reproduce both [published arm totals](../../reference/time-split/arms.tsv). A genome tested for multiple drugs contributes under each drug.

For *E. coli* and cefepime, both arms correctly called 12 of 26 resistant observations and missed five. Mixed-date training corrected the other nine misses and introduced none. Among the 92 susceptible observations, the two arms agreed on every call: both correctly called 89 susceptible and falsely called three resistant. These counts describe the saved calls on this retrospective test set.

See [SURV-T10: fixed-rule net benefit](#surv-t10-fixed-rule-net-benefit) for hypothetical laboratory review values and costs applied to the fixed time-split counts.

The existing [test-study coverage sensitivity](cefepime-surveillance.md#time-study-coverage) excludes the three datasets whose later test set came from one study. Earlier-only training still has more misses for each of the five models. That section gives the exact selection, arms and per-model counts from the public tables. The aggregate result persists under this exclusion. The paired table above gives the directional changes for the random forest in each included dataset.

#### Which studies appeared after both training sets ended?

Across all 24 bacteria–drug pairs, mixed-date training had fewer misses with the same or fewer false alarms in 7, fewer misses with more false alarms in 4, unchanged misses in 5 and more misses in 8. Both arms trained on the same number of records within each pair. The mixed-date arm could include records deposited after some of the tests.

We checked the deposit dates against the two saved sets of predictions. Of the 3,390 test observations, 221 had a genome record deposited strictly after the last training genome in either arm. Of those, 194 came from studies whose **first** genome record for that species in the archived cohort also came after that day. We then checked the training labels. Every training record had a dated lab result matching its recorded class. In 23 of the 24 datasets the last matching label came after the last training genome. Requiring the study to appear after both the training genomes and their matching labels kept exactly the same 194 observations.

| Studies first appearing after both training sets | Resistant tests | Missed with earlier-only training | Missed with mixed-date training | Susceptible tests | False alarms with earlier-only training | False alarms with mixed-date training |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| *P. aeruginosa*, levofloxacin (2 studies) | 27 | 5 | 4 | 12 | 4 | 3 |
| *S. enterica*, sulfamethoxazole/trimethoprim (1 study) | 37 | 34 | 25 | 118 | 5 | 25 |
| Total | 64 | 39 | 29 | 130 | 9 | 28 |

For levofloxacin, mixed-date training caught one more resistant result and removed one false alarm. For sulfamethoxazole/trimethoprim, it caught nine more resistant results on balance and raised 20 more false alarms. The other 22 datasets had no qualifying study. In particular, the *E. coli*/cefepime example above contributes zero observations under this rule. All dates here refer to database deposits. Specimen collection and clinical use have different clocks. [Download the paired counts, dates and denominators for all 24 datasets](../../reference/time-split-paired-errors/date-eligible.tsv)

The download includes the original tests (`original_test`), tests deposited after both arms' last training genome (`record_after_both`), and tests from studies first appearing after that day (`study_after_both`). These are nested groups. Each group has separate rows for resistant and susceptible lab results, including zero denominators. We checked the dates and training membership against the original folds and reproduced the 48 published class rows from the saved predictions. We added the label-date check after counting the genome-date groups. One pair of saved fits per dataset supports this comparison. The [staggered evaluation](../time-split-stagger.md) requires predictions from successive training cutoffs on the same later windows.

#### What would count as an improvement on a fresh test?

The next comparison needs two identified scoring models and a new batch. Before enrollment, record each model's checksum, training-data cutoff and decision threshold. Fix the list of bacteria–drug pairs that both models cover and the studies already present for each species. Use the first 90 consecutive UTC days starting at midnight after both models are frozen. Enroll each newly deposited genome once per covered drug if its study first appears for that species during the window. Timestamp both predictions, including any missing call, before the scoring team can see the lab result. Reconcile later lab results against the whole enrollment list and report missing results and calls by drug. For a claim about future patients, also record specimen collection or enrollment dates.

For each bacteria–drug pair, the research criterion is fewer missed resistant results with no increase in false alarms on the same observations. Show both denominators, both directions of error change and study counts. A tradeoff or a tie stays visible. With a missing class, the pair has no verdict. Incomplete outcomes or calls leave performance on the entire eligible group unresolved.

The fresh comparison has no enrolled cohort or verified pair of model files. The November deposit batch was already used in the outside-study evaluation. The [November overlap correction](../assumption-plan-corrections.md#last-test) and the [prediction contract](../prediction-contract.md) explain what the existing records establish.

### SURV-Q04: Candidate comparison

Did a candidate improve on the current release on the same test lineages while keeping its correct resistant calls for each stated drug group? This uses SURV-T07 and SURV-T06.

Evidence state: paired development errors measured for both lab classes. The reserved release test remains unmeasured. On the 242 species-and-drug datasets in the public stage-3 report, the reference is each dataset's revision 14 best learner, chosen by random-split balanced accuracy and scored on the lineage split. The candidate here excludes the rejected stage-3 step.

For external candidate evaluation, see [SURV-T09: confirmation across clinics](#surv-t09-confirmation-across-clinics) and [SURV-T11: recall including unanswered tests](#surv-t11-unanswered-tests). These paper examples do not establish a GRM result.

Across all 242 development datasets, revision 15 missed 2,435 fewer resistant observations and made 301 more false resistance calls than revision 14. The table counts errors that changed in each direction. A correction means only revision 14 was wrong. A new error means only revision 15 was wrong.

| Development datasets | Lab result | Both correct | Corrected | New errors | Both wrong | Observations |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| All 242 | Resistant | 68,672 | 2,873 | 438 | 9,917 | 81,900 |
| All 242 | Susceptible | 98,268 | 1,489 | 1,790 | 6,408 | 107,955 |
| 34 covered last-line pairs | Resistant | 6,057 | 412 | 0 | 1,200 | 7,669 |
| 34 covered last-line pairs | Susceptible | 13,482 | 0 | 495 | 1,219 | 15,196 |

Across all 242 datasets, resistant misses fell from 12,790 to 10,355. False resistance calls rose from 7,897 to 8,198. Despite the pooled reduction in misses, 16 datasets had fewer correct resistant calls under the candidate, as recorded in the [stage-3 decision table](../../reference/stage3-decision/decision.tsv) under `fewer_resistant_without`. The four cells in each row sum to its class denominator. A genome tested for several drugs contributes to each drug dataset. [Counts by dataset and lab class](../../reference/candidate-paired-errors/development.tsv)

Within the covered last-line subset, the candidate kept all 6,057 resistant calls the release got right and corrected 412 earlier misses. It also introduced 495 false resistance calls and corrected none of the earlier 1,219. The subset is included in the full 242. It covers 34 of the project's 35 species-and-drug pairs and all 14 drugs. *M. tuberculosis* with linezolid was outside the comparison because the program had no organism option for that species. The project defined the roster after seeing earlier development results and before this paired comparison. [Counts for the covered last-line subset](../../reference/candidate-paired-errors/last-line.tsv) · [Coverage exclusions](../../reference/stage3-decision/coverage.tsv)

The audit matched both versions on dataset, sample and outer lineage fold using the same recorded lab class. It reconstructed the candidate calls from the stored component calls and fold choices. All 189,855 eligible observations had both calls. Across all 484 dataset-and-class rows, both versions' error totals matched the recorded development results. The revision 14 errors and denominators also matched the [release index](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/releases/tag/data-rev14-274-20261112) after applying the coverage exclusions to the [release roster](../../reference/learner-overlap/datasets.tsv). These counts measure agreement with recorded lab labels on development observations. They do not measure clinical benefit or performance on future samples.

The separate [net gain of 373 correct resistant calls](../stage3-result.md) compares the candidate with and without the optional stage-3 step. That step was rejected. Neither comparison supplies a result for the reserved release test. The public [source record](../../reference/stage3-decision/README.md) also explains which inputs would be needed to reproduce the original stage-3 comparison.

<a id="paired-errors-by-dataset"></a>

**Changes by dataset**

Count each of the 242 species-and-drug datasets once. Within each lab class, subtract corrected errors from new errors to compare the candidate with the release. A negative difference means fewer errors. The rows show changes in missed resistance and the columns show changes in false resistance calls. [Full paired counts](../../reference/candidate-paired-errors/development.tsv)

| Missed resistance | Fewer false calls | Same number of false calls | More false calls | Datasets |
| --- | ---: | ---: | ---: | ---: |
| Fewer misses | 20 | 14 | 51 | 85 |
| Same number of misses | 3 | 134 | 4 | 141 |
| More misses | 10 | 1 | 5 | 16 |
| All datasets | 33 | 149 | 60 | 242 |

Both error counts fell in 20 datasets. In another 51, fewer resistant observations were missed but more susceptible observations were called resistant. The candidate introduced at least one new miss in 46 datasets. Of those, 26 had fewer misses overall, four had the same total, and 16 had more. A lower total can hide a previously correct call that was lost.

Within the 34 covered last-line datasets, 19 had fewer misses. Of those 19, 13 also had more false resistance calls and six had the same number. The other 15 datasets had the same number of misses, and one of those 15 (`escherichia_coli__colistin`) introduced 7 false resistance calls with 0 corrections (making 14 of 34 datasets with more false calls overall). None of the 34 introduced a new miss. These are counts of datasets in this development comparison; a large and a small dataset each contribute one. [Covered last-line counts](../../reference/candidate-paired-errors/last-line.tsv)

**Does one dataset determine the result?** Across all 242 datasets, the candidate had 2,435 fewer misses and 301 more false resistance calls. Leaving out each dataset in turn gave 1,843 to 2,481 fewer misses and 130 to 633 more false calls. Both directions held in all 242 omissions. These ranges describe sensitivity to the included datasets. They are not confidence intervals.

The 208 datasets outside the last-line subset had 194 fewer false calls across 92,759 susceptible observations. One of the 208 omissions reversed that result to 138 more false calls. Giving each dataset equal weight also reversed the direction: the pooled false-call rate fell by 0.21 percentage points, while the mean of the 208 within-dataset rate changes rose by 0.36 points. For each dataset, the rate change is new false calls minus corrected false calls, divided by its susceptible denominator. The pooled rate weights datasets by that denominator. These two summaries answer different questions about the same development observations.

<a id="independent-clinical-evaluation"></a>

The [10 December 2026 search](#clinical-evaluation-search) found no public primary report evaluating released [revision 14](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/releases/tag/data-rev14-274-20261112) in a clinical cohort independent of development. Unpublished or unindexed evaluations could be missed.

GRM's [15 November archive test](../other-database-test.md) evaluated the set covering machine, decision tree and lasso on NCBI Pathogen Detection genomes. The [nine-species inventory](../../reference/other-database/species.tsv) totals 13,377 scored genomes, including at least 3,296 from projects that also supplied training genomes. Matching BioSample and assembly identifiers were excluded, with missing identifiers limiting the check. Project overlap alone cannot establish that the same patient was sampled twice.

<a id="archive-method-coverage"></a>

The [pilot plan](../../reference/other-database/plan/PLAN.md#3-candidate-funnel-in-order-each-step-counted) gives available models the same genomes for each drug; the [extension](../../reference/other-database/plan/ADDENDUM.md) retains that rule. In the [public dataset table](../../reference/other-database/datasets.tsv), select lasso rows with `estimable=yes` for the shared three-method roster. Each also has SCM and CART results. All three rows agree on class counts, with no missing model calls on resistant or susceptible observations.

Each observation is one genome and drug after repeat lab reports are combined. [Eligibility](../other-database-test.md#rule) requires at least 25 resistant and 25 susceptible observations with calls, plus a published lineage figure. The shared extension roster covers seven of its eight species. The [label rule](../../reference/other-database/plan/PLAN.md#4-labels) groups intermediate, susceptible-dose-dependent and reduced-susceptibility results as I.

| Part | Datasets | Scored | Resistant | Susceptible | I only | No lab call |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| *E. coli* pilot | 4 | 3,378 | 693 | 1,423 | 122 | 1,140 |
| Extension | 24 | 21,715 | 4,779 | 16,348 | 401 | 187 |

The four lab categories add to the scored total in each row; neither roster has conflicting labels. Miss rates use resistant observations and false-resistance rates use susceptible observations as their denominators.

<a id="archive-shared-errors"></a>

Summing the [published errors](../../reference/other-database/datasets.tsv) on the shared four-dataset pilot and 24-dataset extension rosters gives the following descriptive counts. Each fraction is errors out of the corresponding lab class.

| Cohort | Method | Missed resistance | False resistance |
| --- | --- | ---: | ---: |
| *E. coli* pilot | Rule-based model | 123 of 693 | 96 of 1,423 |
| *E. coli* pilot | Decision tree | 105 of 693 | 154 of 1,423 |
| *E. coli* pilot | Lasso regression | 118 of 693 | 87 of 1,423 |
| Extension | Rule-based model | 287 of 4,779 | 336 of 16,348 |
| Extension | Decision tree | 341 of 4,779 | 273 of 16,348 |
| Extension | Lasso regression | 229 of 4,779 | 316 of 16,348 |

In the pilot, the tree missed 18 fewer of the 693 resistant observations than the rule-based model, while falsely calling 58 more of the 1,423 susceptible observations resistant.

For *E. coli* cefazolin, SCM and CART miss 107 and 85 of the same 313 resistant observations. They falsely call 44 and 103 of the same 608 susceptible observations resistant. CART therefore has 22 fewer misses and 59 more false calls. To count corrected and introduced errors for either class, one more count is needed: observations both methods got wrong. The [public record](../../reference/other-database/README.md#files) has no individual labels or predictions to reconstruct those switches. These are comparisons within the archived tests.

An independent clinical evaluation would identify the fixed release and evaluator, clinical sites and dates, separation of patients and samples from development, and laboratory reference methods. Each species and drug needs resistant totals and misses, plus susceptible totals and false resistance calls. Existing samples could support a retrospective evaluation. Prospective evidence also needs enrollment recorded as it happens and predictions recorded before clinical reference results become known.

The [newly deposited studies](../outside-study-results.md#revision-14) used revision 12 reports. Their later comparison documents equivalence of the scored models with revision 14, without a new clinical evaluation. These archive and development results retain their original cohorts.

<a id="surv-t09-confirmation-across-clinics"></a>

<details open>
<summary>Confirmation at a second clinic</summary>

[Abeku et al. (2008)](https://link.springer.com/article/10.1186/1475-2875-7-202) compared Paracheck Pf rapid tests with blinded expert microscopy among clinically diagnosed malaria patients at two health centres, December 2005 through March 2006. Both clinics used the manufacturer's interpretation rule. The reference outcome was microscopically detected *P. falciparum* infection. The detailed Results give these cells:

| Clinic | Both positive | Rapid only | Microscopy only | Both negative |
| --- | ---: | ---: | ---: | ---: |
| Kilibwoni, Kenya | 9 | 1 | 1 | 989 |
| Kebisoni, Uganda | 554 | 220 | 55 | 408 |

Kilibwoni's sensitivity was 9/10 and specificity 989/990. Applying those fractions to Kebisoni's 609 microscopy-positive and 628 microscopy-negative patients gives `(609 × 9/10) / [(609 × 9/10) + (628 × 1/990)] = 99.9%`. This retrospective calculation assumes both fractions apply at the second clinic. Microscopy actually confirmed 554 of 774 positive rapid tests there (71.6%), so the estimate exceeds the observed share by 28.3 pp. The source sensitivity rests on only ten reference-positive patients.

<a id="clinic-confirmation-uncertainty"></a>

Equal-tailed 97.5% [Clopper-Pearson intervals](https://barestatistics.nl/uploads/1/1/7/9/11797954/clopper__pearson_1934.pdf) for Kenya's 9/10 sensitivity and 989/990 specificity give at least 95% simultaneous coverage by [Bonferroni's inequality](https://itl.nist.gov/div898/handbook/prc/section4/prc473.htm).

Fixing Uganda's microscopy-positive count at 609 of 1,237 patients and substituting both lower limits and then both upper limits into the formula above gives a 95% confidence interval for expected confirmation of 98.7% to just under 100%. This assumes both Kenyan accuracy rates apply in Uganda.

For the 554 of 774 positive rapid tests confirmed in Uganda, the separate 95% exact binomial confidence interval is 68.3% to 74.7% ([method](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/binom.test.html)). Both calculations assume independent presentations and a common probability within each source reference class or target positive-test group. The source sampling range remains above the local interval under those assumptions. These separate intervals do not give a joint interval for the between-clinic difference or allow for changes in accuracy between sites.

The detailed cells total 2,237 patients; the abstract says 2,241. The later Results error counts identify 609 as microscopy-positive, despite the opening sentence's rapid-test label. The cells reproduce the rates in [Figure 3](https://link.springer.com/article/10.1186/1475-2875-7-202/figures/3).

This checks performance in another clinical population, unlike [fixing the mix of existing datasets](#fixed-dataset-mix) or [weighting selective verification](#surv-t08-selective-verification). For GRM, the calculation needs the resistant share in an independent clinic, a fixed model and cutoff, comparable lab labels, and sensitivity and specificity that apply there. Checking it needs the clinic's positive-call total and confirmed count, verified completely or through a documented representative sample. This descriptive example establishes neither a cause for the mismatch nor a GRM accuracy gain.

</details>

<a id="clinical-evaluation-search"></a>

<details>
<summary>Search on 10 December 2026</summary>

The identifier query used quoted project name, site, repository name and release tag, plus a title/abstract branch for GRM, revision 14 and antimicrobial or antibiotic. [PubMed][clinical-search-1] returned 0 records; [Europe PMC][clinical-search-2] returned 3.

OpenAlex returned 4 records for the [quoted project name][clinical-search-3], 0 for the [site][clinical-search-4] and 0 for the [release tag][clinical-search-5]. The three Europe PMC records were among those four. [ClinicalTrials.gov][clinical-search-6] returned 0 registrations for the quoted name, site or release tag.

The [pneumonia paper](https://pidjournal.com/doi/pdf/10.5005/jp-journals-10081-1532) proposes future genomic work; the [cholera paper](https://www.dovepress.com/article/download/122927) uses ResFinder. The other matches concern breast cancer and splicing. None evaluates this release.

A separate title/abstract search for GRM, antimicrobial or antibiotic resistance, and clinical, diagnostic, validation or prediction terms returned 2 [PubMed records][clinical-search-7] and 1 [Europe PMC record][clinical-search-8]; both papers predate revision 14. The linked queries retain their exact syntax for a later search. Results can change as indexes update.

</details>

[clinical-search-1]: https://pubmed.ncbi.nlm.nih.gov/?term=%28%22Genomic%20Resistance%20Mapping%22%5BAll%20Fields%5D%20OR%20%22genomicresistance.com%22%5BAll%20Fields%5D%20OR%20%22Genomic-Resistance-Mapping-GRM-%22%5BAll%20Fields%5D%20OR%20%22data-rev14-274-20261112%22%5BAll%20Fields%5D%20OR%20%28GRM%5BTitle%2FAbstract%5D%20AND%20%22revision%2014%22%5BTitle%2FAbstract%5D%20AND%20%28antimicrobial%5BTitle%2FAbstract%5D%20OR%20antibiotic%5BTitle%2FAbstract%5D%29%29%29
[clinical-search-2]: https://europepmc.org/search?query=%22Genomic%20Resistance%20Mapping%22%20OR%20%22genomicresistance.com%22%20OR%20%22Genomic-Resistance-Mapping-GRM-%22%20OR%20%22data-rev14-274-20261112%22%20OR%20%28TITLE_ABS%3AGRM%20AND%20TITLE_ABS%3A%22revision%2014%22%20AND%20%28TITLE_ABS%3Aantimicrobial%20OR%20TITLE_ABS%3Aantibiotic%29%29
[clinical-search-3]: https://api.openalex.org/works?search=%22Genomic+Resistance+Mapping%22&per_page=100
[clinical-search-4]: https://api.openalex.org/works?search=%22genomicresistance.com%22&per_page=100
[clinical-search-5]: https://api.openalex.org/works?search=%22data-rev14-274-20261112%22&per_page=100
[clinical-search-6]: https://clinicaltrials.gov/api/v2/studies?query.term=%22Genomic+Resistance+Mapping%22+OR+%22genomicresistance.com%22+OR+%22data-rev14-274-20261112%22&format=json&countTotal=true&pageSize=100
[clinical-search-7]: https://pubmed.ncbi.nlm.nih.gov/?term=GRM%5BTitle%2FAbstract%5D%20AND%20%28%22antimicrobial%20resistance%22%5BTitle%2FAbstract%5D%20OR%20%22antibiotic%20resistance%22%5BTitle%2FAbstract%5D%29%20AND%20%28clinical%5BTitle%2FAbstract%5D%20OR%20diagnos%2A%5BTitle%2FAbstract%5D%20OR%20validat%2A%5BTitle%2FAbstract%5D%20OR%20predict%2A%5BTitle%2FAbstract%5D%29
[clinical-search-8]: https://europepmc.org/search?query=TITLE_ABS%3AGRM%20AND%20%28TITLE_ABS%3A%22antimicrobial%20resistance%22%20OR%20TITLE_ABS%3A%22antibiotic%20resistance%22%29%20AND%20%28TITLE_ABS%3Aclinical%20OR%20TITLE_ABS%3Adiagnos%2A%20OR%20TITLE_ABS%3Avalidat%2A%20OR%20TITLE_ABS%3Apredict%2A%29

#### Dataset coverage

The [study inventory](../../reference/study-split/datasets.tsv) contains 70 datasets, the [time inventory](../../reference/time-split/datasets.tsv) 24, and the candidate roster above 242. Together they cover 244 distinct species and antibiotic combinations. Count each dataset once, regardless of models or draws. All three inventories list `dataset` slug keys directly, so they join by `dataset` (and match the keys in the [key registry](../../scripts/c3-inputs/lists.tsv)).

| Inventories | Shared datasets |
| --- | ---: |
| Study and time | 12 |
| Study and candidate | 68 |
| Time and candidate | 24 |
| All three | 12 |

The pairwise counts include the 12 datasets in all three. Every time-split dataset appears in the candidate roster. These overlaps do not establish which individual observations were scored across reports.

Within each report, the [study arms](../study-split.md#folds) score the same cohort over a full draw, the [time arms](../time-split.md#method) score the same later tests, and the [stage-3 arms](../stage3-result.md) use the same observations and lineage folds. Comparing errors across reports on identical tests would require each method's counts on the same identified test set.

The [secondary stage-3 reading](../../reference/stage3-decision/decision.tsv) reports 228 usable datasets after excluding observations flagged by intermediate lab records. Its dataset list is unpublished, so its overlap with these inventories cannot be calculated from the public record.

For all four questions, a recorded laboratory label is the comparison target. Agreement with that label does not demonstrate a patient benefit. No result on the reserved release test is established by this catalog.

## Worked example

The random forest's two arms are `past`, trained on earlier public records, and `study-out`, trained on a size- and class-matched mix of earlier and later records. Both exclude the test studies from training and score the same later test set. See the [time-split method](../time-split.md#method).

The counting unit is a genome and antibiotic observation within a dataset. The 24 datasets cover four species. A genome tested for several antibiotics contributes once to each corresponding dataset. The two observed classes have separate denominators: 1,729 resistant and 1,661 susceptible genome-and-antibiotic pairs. Neither is a count of independent patients.

| Observed class | Training arm | Correct calls | Errors | Class total |
| --- | --- | ---: | ---: | ---: |
| Resistant | Earlier only (`past`) | 1,121 | 608 | 1,729 |
| Resistant | Mixed dates (`study-out`) | 1,173 | 556 | 1,729 |
| Susceptible | Earlier only (`past`) | 1,452 | 209 | 1,661 |
| Susceptible | Mixed dates (`study-out`) | 1,503 | 158 | 1,661 |

<a id="dataset-error-directions"></a>

For this fixed random forest, pair the [published rows](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/428ab2d49d8e294b6f86f22b0bdf56dd29e2b199/reference/time-split/fits.tsv) by dataset and subtract `past` from `study-out`. Rows classify the change in resistant misses (`fn`); columns classify the change in susceptible false resistance calls (`fp`). Each cell counts species-and-drug datasets tested on the same later observations.

| Resistant misses | False calls fell | False calls tied | False calls rose |
| --- | ---: | ---: | ---: |
| Fell | 3 | 4 | 4 |
| Tied | 3 | 2 | 0 |
| Rose | 6 | 1 | 1 |

Both error counts fell in 3 of 24 datasets, moved in opposite directions in 10 of 24, and rose together in 1 of 24. At least one count was unchanged in the remaining 10 datasets. These directions describe dataset totals across the two observed classes. The [paired time-split table](#surv-q03-time-split-errors) counts switches on the same tests. This development comparison does not measure a release gain.

<a id="errors-and-log-loss"></a>

On these same 24 datasets, compare the change in all wrong calls (misses plus false calls) with the change in mean log loss after switching from earlier-only to mixed-date training. Cells count datasets, using the unrounded [fit values](../../reference/time-split/fits.tsv). Lower log loss means a smaller average penalty for the probabilities assigned to the lab outcomes.

| Wrong calls | Lower log loss | Same log loss | Higher log loss |
| --- | ---: | ---: | ---: |
| Fewer | 10 | 0 | 4 |
| Same | 1 | 0 | 2 |
| More | 1 | 0 | 6 |

The cells sum to 24 datasets. Four of the 14 datasets with fewer wrong calls had higher log loss. For *S. enterica* chloramphenicol, misses fell from 34 to 33 among 82 resistant tests, and false calls from 18 to 17 among 142 susceptible tests. That is 52 to 50 wrong calls on the same 224 tests, while mean log loss rose from 0.6321 to 0.7379. [Public counts and loss sums](../../reference/time-split/fits.tsv)

Log loss uses probabilities, with [clipping](#score-calibration), whereas calls use the 0.5 cutoff. Scores can change without crossing that cutoff. The published [`time` contrast](../../reference/time-split/contrasts.tsv) has the opposite sign: earlier-only minus mixed-date. These aggregate results leave individual score changes and future performance unresolved.

<a id="loss-contributions"></a>

In all four datasets, loss from the remaining scores increased. The [extreme-error](#extreme-score-errors) contribution was unchanged in three and fell in one. Both contributions use the full test count as their denominator. For *S. enterica* tetracycline, wrong calls fell from 60 to 48 among 218 tests. Extreme-error loss fell by 0.042249 per test; remaining loss rose by 0.079987, so mean loss rose by 0.037738. The remaining scores include correct calls at either extreme; the public totals do not divide their loss between correct and wrong calls. [Loss sums](../../reference/time-split/fits.tsv) and [component definition](../../scripts/time-split/record.py#L185-L196)

<a id="dataset-weighting"></a>

The same [public counts](../../reference/time-split/fits.tsv) support two summaries of the error-rate change, mixed-date minus earlier-only. The equal-weight mean averages all 24 dataset changes, including ties. All 24 datasets contain observations in both classes. Pooling divides the change in total errors by the class total, giving more weight to datasets with more observations in that class. Changes below are in pp; negative values mean lower error rates.

| Error rate | Equal weight | Pooled |
| --- | ---: | ---: |
| Missed resistance | -4.65 | -3.01 |
| False resistance | -4.15 | -3.07 |

The pooled changes are `100 × (556 - 608) / 1,729` and `100 × (158 - 209) / 1,661`. Each dataset's change also matches [contrasts.tsv](../../reference/time-split/contrasts.tsv): its `time` contrast is earlier-only minus mixed-date for recall and specificity, which equals mixed-date minus earlier-only for the complementary error rates. These averages do not establish an improvement in every dataset or identify which individual tests changed.

<a id="single-dataset-sensitivity"></a>

Leaving out one dataset at a time tests how much these summaries depend on a single dataset. For each of the 24 omissions, recompute both summaries from the remaining 23 datasets in the [same public RF rows](../../reference/time-split/fits.tsv), without refitting. For each class, the pooled change is `100 × (remaining mixed errors - remaining earlier errors) / remaining class total`; the equal-weight change averages the 23 dataset rate differences, including ties. Each range below gives the smallest and largest changes across omissions, in pp.

| Error rate | Pooled range | Equal-weight range |
| --- | ---: | ---: |
| Missed resistance | -4.66 to +0.85 | -6.95 to -1.56 |
| False resistance | -4.62 to -1.60 | -5.03 to -2.79 |

Removing *S. enterica* ciprofloxacin is the only omission that reverses the pooled drop in missed resistance: earlier-only training missed 521 of the remaining 1,642 resistant observations, and mixed-date training missed 535. In the omitted dataset, misses fell from 87 to 21 among 87 resistant observations. Those 66 fewer misses outweighed the 14 additional misses elsewhere. Pooled false resistance still falls after every omission, and both equal-weight error rates fall after all 24 omissions. These calculations reuse observed test results and establish no performance on future isolates.

<a id="five-method-omission"></a>

<details open>
<summary>Same omission across five methods</summary>

This follow-up selected *S. enterica* ciprofloxacin from the completed random-forest analysis above, then kept that omission fixed for the other four published methods. It compares the same `past` and `study-out` arms using [per-dataset counts](../../reference/time-split/fits.tsv), without refitting. Each cell gives earlier-only errors, mixed-date errors and their difference, mixed minus earlier. Negative differences mean fewer errors.

Misses are lab-resistant observations called susceptible. Each count is out of 1,729 resistant observations across all 24 datasets or 1,642 across the remaining 23.

| Method | All 24 | Remaining 23 |
| --- | ---: | ---: |
| Random forest | 608 to 556 (-52) | 521 to 535 (+14) |
| Set covering machine | 478 to 429 (-49) | 458 to 408 (-50) |
| Decision tree | 491 to 408 (-83) | 405 to 387 (-18) |
| Boosted trees | 505 to 470 (-35) | 485 to 449 (-36) |
| Lasso | 444 to 427 (-17) | 423 to 416 (-7) |

False calls are lab-susceptible observations called resistant. Each count is out of 1,661 susceptible observations across all 24 datasets or 1,617 across the remaining 23.

| Method | All 24 | Remaining 23 |
| --- | ---: | ---: |
| Random forest | 209 to 158 (-51) | 209 to 158 (-51) |
| Set covering machine | 260 to 284 (+24) | 258 to 283 (+25) |
| Decision tree | 391 to 313 (-78) | 388 to 311 (-77) |
| Boosted trees | 217 to 194 (-23) | 215 to 193 (-22) |
| Lasso | 214 to 215 (+1) | 213 to 202 (-11) |

Only the random forest reverses direction for missed resistance. Only lasso reverses for false resistance: the omitted dataset had 1 then 13 false calls among 44 susceptible observations, offsetting 11 fewer elsewhere. All-24 totals match the [published arm totals](../../reference/time-split/arms.tsv); subtracting the omitted row reproduces each remaining-23 total. Methods reuse test observations, and a genome can enter several drug datasets. This observed sensitivity does not measure future performance.

</details>

As a separate methods example, [Austin et al. (2016), section 3.2 and Table 2](https://repub.eur.nl/pub/94857/REPUB_94857_OA.pdf#page=5), studied one-year mortality prediction after heart-failure admission across 90 hospitals. They measured risk ranking with the c-statistic and combined hospital-specific performance using random-effects meta-analysis. Their overall estimates were similar across approaches, while performance varied between hospitals. This illustrates why variation across settings matters. Their clinical endpoint, ranking measure and random-effects method differ from GRM's error rates and equal-weight average; their estimates do not measure a GRM gain.

For the resistant class, the pooled table sums `tp`, `fn` and `test_resistant` in [fits.tsv](../../reference/time-split/fits.tsv), restricted to `learner=rf` and the two named arms. These totals also match [arms.tsv](../../reference/time-split/arms.tsv). The miss counts are 1,729 minus 1,121 and 1,729 minus 1,173; their difference is 608 minus 556, or 52.

Let A count observations missed only by earlier-only training, and B those missed only by mixed-date training. The pooled totals establish A minus B = 52. They do not determine A, B, or the number both arms missed.

Using [each dataset's counts](../../reference/time-split/fits.tsv) gives tight feasible bounds of 119 to 376 observations missed only by earlier-only training and 67 to 324 missed only by mixed-date training. Both directions occurred among the 1,729 observations. These bounds carry no confidence level. The shared-miss count can range from 232 to 489. Subtracting that same count from 608 and 556 gives paired endpoints (119, 67) and (376, 324), each separated by 52. The [observed pairing](#surv-q03-time-split-errors) gives 139 earlier-only misses, 87 mixed-date-only misses and 469 shared misses.

Among the 1,661 susceptible observations, mixed-date training made 51 fewer false resistance calls: 158 versus 209. The [existing per-arm counts](../time-split.md#per-arm) give the correct susceptible calls; `tn + fp` in each of the 24 paired dataset rows verifies the common susceptible denominator.

The per-dataset margins give tight feasible bounds of 79 to 205 false calls only under earlier-only training and 28 to 154 only under mixed-date training. Thus both corrected and new false calls occurred. Shared false calls range from 4 to 130. Subtracting the same shared count from 209 and 158 gives paired endpoints (79, 28) and (205, 154), each separated by 51. These bounds carry no confidence level. The [observed pairing](#surv-q03-time-split-errors) gives 93 earlier-only false calls, 42 mixed-date-only false calls and 116 shared false calls.

Both summaries are descriptive point estimates. The original analysis summarizes differences over datasets, with uncertainty across species. First-public date, study composition, place and laboratory methods can vary together, so this contrast does not isolate a biological cause or establish prospective performance. Those limits are part of the [published evaluation](../time-split.md#limits).

<details>
<summary>Rebuild the example from public files</summary>

Run from the repository root with Python's standard library. For each observed class, the first two lines print class, arm, dataset count, class denominator, correct calls and errors. The next three lines print the summed feasible bounds. Within each dataset and class, shared errors range from `max(0, past_errors + mixed_errors - class_total)` to `min(past_errors, mixed_errors)`. Both directional counts use that same overlap. This reads only the committed aggregate table.

```sh
python3 - <<'PY'
import csv
with open('reference/time-split/fits.tsv') as source:
    rows = list(csv.DictReader(source, delimiter='\t'))
selected = [r for r in rows if r['learner'] == 'rf' and r['arm'] in ('past', 'study-out')]
by_arm = {arm: {r['dataset']: r for r in selected if r['arm'] == arm}
          for arm in ('past', 'study-out')}
assert len(selected) == 48 and len(by_arm['past']) == len(by_arm['study-out']) == 24
assert by_arm['past'].keys() == by_arm['study-out'].keys()
for label, right, wrong in (('resistant', 'tp', 'fn'), ('susceptible', 'tn', 'fp')):
    bounds = []
    for dataset, past in by_arm['past'].items():
        mixed = by_arm['study-out'][dataset]
        p, m = int(past[wrong]), int(mixed[wrong])
        n = int(past[right]) + p
        assert n == int(mixed[right]) + m
        low, high = max(0, p + m - n), min(p, m)
        bounds.append((n, p, m, low, high))
    n, p, m, low, high = map(sum, zip(*bounds))
    print(label, 'past', len(bounds), n, n - p, p)
    print(label, 'study-out', len(bounds), n, n - m, m)
    print(label, 'both', low, high)
    print(label, 'past only', p - high, p - low)
    print(label, 'mixed only', m - high, m - low)
PY
```

The public record's existing verification command is `python3 -I scripts/time-split/record.py --check reference/time-split`. It compares the aggregate files and checksums without opening per-genome inputs.

</details>

<a id="score-calibration"></a>

For *K. pneumoniae* tested against tigecycline, the earlier-only random forest called all 99 later observations susceptible: 45 were resistant and 54 susceptible. Its [published row](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/time-split/fits.tsv#L184) records four scores exactly 0 or 1. All scores were below 0.5, so those four were zeros.

The [score definitions](https://github.com/editnori/Genomic-Resistance-Mapping-GRM-/blob/1a482004fb092f6b678151853f8151885a6c8fc9/reference/time-split/README.md#L163) identify exactly one resistant observation with a score at most 0.0001. The four zeros give a minimum band size of four; that one resistant observation plus all 54 susceptible observations gives a maximum of 55.

| Original score | Resistant observations | Possible band total | Observed resistant share |
| --- | ---: | ---: | ---: |
| 0 to 0.0001 | 1 | 4 to 55 | 1/55 to 1/4, or 1.8% to 25% |

These are arithmetic bounds for this selected group and carry no confidence level. One resistant event in this band does not establish systematic or future miscalibration.

Probability calibration compares predicted scores with observed resistant shares. The [random forest](../../src/learn/tree.rs) averages class-weighted tree scores. The [loss calculation](../../scripts/time-split/record.py) uses that score as a probability after clipping it to [0.0001, 0.9999]. Every score in this low band becomes 0.0001 for log loss. Clipping does not change the original score or measure a lab frequency.

<a id="extreme-score-errors"></a>

Across all 24 datasets, both random-forest arms scored the same 1,729 lab-resistant and 1,661 lab-susceptible genome-and-drug observations. A low error means a resistant observation scored at or below 0.0001. A high error means a susceptible observation scored at or above 0.9999. These use the original scores. The table counts errors and datasets with at least one such error. [Fit counts](../../reference/time-split/fits.tsv) [Arm totals](../../reference/time-split/arms.tsv)

| Training arm | Affected datasets | Extreme errors | Low errors | High errors |
| --- | ---: | ---: | ---: | ---: |
| Earlier only | 4 of 24 | 5 | 2 to 5 | 0 to 3 |
| Mixed dates | 3 of 24 | 9 | 5 to 9 | 0 to 4 |

Two datasets in each arm require at least one low error. None requires a high error, but high errors remain possible in both arms. For each dataset, low errors range from `max(0, extreme errors - false calls)` to `min(extreme errors, misses)`. Sum these limits over the 24 datasets. High errors equal the extreme-error total minus the chosen low count, so the two ranges cannot be chosen independently. [Counting rule](../../scripts/time-split/record.py)

A full-range calibration comparison still needs band limits, test counts, resistant counts and mean original scores in each band, per dataset, arm and draw. The [time-split](../../reference/time-split/README.md#files) and [study-split](../../reference/study-split/README.md#files) tables lack those totals across the full score range.

<a id="clinical-cefepime-calibration"></a>

[Hebert et al. (2020)](https://journals.asm.org/doi/full/10.1128/aac.02236-19) predicted cefepime susceptibility in hospitalized adults with a urinary tract infection diagnosis. Each patient's first urine culture from their most recent qualifying admission counted once. The outcome was susceptible only when all included organisms were measured or assumed susceptible; intermediate results counted resistant. GRM instead labels one genome and drug.

A random fifth of 6,366 adults was reserved for validation. [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7318043/#T2) reports validation AUC 0.650 (95% CI 0.618 to 0.681), a measure of ranking. Its modified Hosmer-Lemeshow goodness-of-fit P = 0.09 has no separate validation label; goodness of fit also informed model selection.

[Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7318043/figure/F2/) shows predicted-score distributions and four constructed patient profiles, without observed outcomes by score band. The cefepime validation patient count and susceptible total are unreported. Reproducing a band's calibration needs its limits, patient count, observed susceptible count and mean predicted susceptibility. [Supplementary Tables S1 to S4](https://journals.asm.org/action/downloadSupplement?doi=10.1128/aac.02236-19&file=aac.02236-19-s0001.pdf) do not provide these validation quantities.

<a id="confirmed-resistant-calls"></a>

Positive predictive value (PPV) is the share of the model's resistant calls that match a resistant lab label. At the [0.5 cutoff](../time-split.md#method), sum `tp` and `fp` over the 24 [random-forest fits](../../reference/time-split/fits.tsv) per arm and divide `tp` by `tp + fp`. The sums match the [published arm totals](../../reference/time-split/arms.tsv). The last column counts datasets with no resistant calls.

| Training arm | PPV | Empty call groups |
| --- | ---: | ---: |
| Earlier only | 1,121 of 1,330 calls (84.3%) | 2 of 24 |
| Mixed dates | 1,173 of 1,331 calls (88.1%) | 0 of 24 |

Both arms tested the same 3,390 genome-and-drug observations: 1,729 lab-resistant and 1,661 lab-susceptible. Their sets of resistant calls can contain different observations. These proportions describe this test population; confirmation in clinical use would need evidence from that population.

Earlier-only training made no resistant calls for *K. pneumoniae* tigecycline or *S. enterica* ciprofloxacin. An empty called-positive group has no measured PPV. A measured 0% would require at least one resistant call and no matching resistant labels. For tigecycline, earlier-only recall was a measured 0 of 45 resistant observations, while PPV was undefined. Mixed-date PPV was 16 of 20 calls.

Recall uses the lab-resistant observations as its denominator, including those the model missed. [Calibration](#score-calibration) asks whether score values agree with observed resistant shares across score groups. PPV summarizes the calls at or above the cutoff and does not check the scores across their full range.

<a id="fixed-dataset-mix"></a>

Of the 24 datasets, 22 have resistant calls in both arms. Both arms tested the same 3,160 genome-and-drug observations in those 22 datasets. The [public fits](../../reference/time-split/fits.tsv) give the pooled counts below. To standardize, keep each dataset's share of the 1,330 earlier-only resistant calls as its weight in both arms, then take the weighted mean of dataset PPVs. Only the pooled row reports counts; the standardized row reports weighted averages.

| Summary | Earlier only | Mixed dates | Change in pp |
| --- | ---: | ---: | ---: |
| Pooled calls | 1,121 of 1,330 (84.29%) | 1,091 of 1,245 (87.63%) | +3.34 |
| Standardized rates | 84.29% | 86.44% | +2.16 |

Differences use unrounded rates. The increase persists with fixed dataset weights, with a smaller magnitude than pooling. The two other datasets had no earlier resistant calls and therefore no earlier weight. They contributed 82 matching resistant labels among 86 mixed-date calls; those counts are outside both 22-dataset rows.

This is a retrospective sensitivity check. Fixing dataset weights does not fix which observations each arm calls resistant within a dataset. It does not identify individual call switches or establish clinical performance elsewhere.

<a id="paired-confirmation-uncertainty"></a>

The +2.16 pp difference across the 22 common datasets remains descriptive. The [public class totals](../../reference/time-split/fits.tsv) determine how many observations both arms called resistant in 4 of 44 dataset/class groups; the other 40 require paired observations. The [paired time-split table](#surv-q03-time-split-errors) now supplies every group: shared resistant calls are both correct in the resistant class and both wrong in the susceptible class.

An interval must also account for [shared genomes and studies](../time-split.md#method). For uncertainty across genomes, keep all drug results for each genome together. For uncertainty across independent studies, keep each study's genomes and drug results together. The public margins supply neither these grouped paired counts nor the covariances needed for an interval. Keep the earlier-call weights fixed for uncertainty about this particular mix. If the mix is also sampled, recalculate weights within each sample.

In a separate [coronary-disease example](https://pmc.ncbi.nlm.nih.gov/articles/PMC3756153/#T1), all 871 patients received both tests and angiography. Angiography confirmed disease in the following positive results:

| Test | Confirmed positives |
| --- | ---: |
| Exercise stress test | 502 of 570 |
| Chest-pain history | 554 of 620 |

Of the 871 patients, 495 were positive on both tests. [Kosinski's paired score test](https://pmc.ncbi.nlm.nih.gov/articles/PMC3756153/#S10) accounts for shared patients when testing equal PPVs, giving p = 0.37. It did not establish a PPV difference in that clinical sample.

<a id="confirmed-susceptible-calls"></a>

A score below 0.5 calls susceptible. In the same 24 [random-forest datasets](../../reference/time-split/fits.tsv), labs confirmed susceptibility in 1,452 of 2,060 earlier-only calls and 1,503 of 2,059 mixed-date calls. These fractions are the negative predictive values (NPVs). The table reports their complements: resistant lab labels among susceptible calls. The sums match the [published arm totals](../../reference/time-split/arms.tsv).

All 24 datasets have susceptible calls in both arms. The primary comparison keeps each dataset's share of the 2,060 earlier susceptible calls as its weight in both arms. The last two rows are sensitivity analyses restricted to the 22 datasets with earlier resistant calls. The final row uses the previously published [resistant-call weights](#fixed-dataset-mix). Weighted rows are averages of rates. Only the pooled rows report observed counts. Changes use unrounded rates, mixed dates minus earlier only.

| Summary | Earlier only | Mixed dates | Change in pp |
| --- | ---: | ---: | ---: |
| All 24, pooled | 608 of 2,060 (29.51%) | 556 of 2,059 (27.00%) | -2.51 |
| All 24, fixed susceptible-call weights | 29.51% | 26.77% | -2.74 |
| 22 with earlier resistant calls, pooled | 476 of 1,830 (26.01%) | 506 of 1,915 (26.42%) | +0.41 |
| Same 22, fixed resistant-call weights | 27.97% | 28.23% | +0.26 |

The restriction already reverses the sign before weighting. It excludes *K. pneumoniae* tigecycline and *S. enterica* ciprofloxacin, which contributed 132 resistant labels among 230 earlier susceptible calls and 50 among 144 mixed-date calls. Those groups are part of the full 2,060 and 2,059 call totals.

Both arms tested the same 1,729 lab-resistant and 1,661 lab-susceptible genome-and-drug observations. Their susceptible-call groups can contain different observations, even with fixed dataset weights. A genome tested against several drugs counts under each drug. The [paired counts](#surv-q03-time-split-errors) report switches by dataset and class. Performance in another clinical population remains unmeasured.

<a id="surv-t10-fixed-rule-net-benefit"></a>

<details open>
<summary>Fixed rules and the cost of acting</summary>

[Vickers, Cronin and Gönen's Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3531575/#T1) reports cancer in 192 of 740 biopsied men. The [cohort](https://link.springer.com/article/10.1186/1741-7015-6-19) included 740 of 858 biopsied men; 118 lacked measurements or examination findings. The authors' illustrative willingness to biopsy at a one-in-five cancer risk assigns an unnecessary biopsy a cost of one quarter of a cancer detection. That preference values acting; the test cutoffs below classify results.

Net benefit per 100 men is `100 × (cancers flagged - other flags/4) / 740`, in cancer-detection equivalents. PSA means prostate-specific antigen.

| Fixed biopsy rule | Flagged with cancer | Flagged without cancer | Net benefit |
| --- | ---: | ---: | ---: |
| Free-to-total PSA ratio below 0.20 | 174 | 330 | 12.36 |
| Human kallikrein 2 above 0.075 ng/mL | 97 | 118 | 9.12 |

All 740 men underwent biopsy. These are valued hypothetical referrals. From the paired table, a normal approximation assuming independent men gives a difference of 3.24 units per 100, with an approximate 95% confidence interval of 0.47 to 6.02. This interval is calculated here from the published cells.

For GRM, suppose each fixed random-forest resistant call prompts an additional laboratory review. Relative to no review, credit one unit for a flag with a resistant lab label and charge `w ≥ 0` units for a flag with a susceptible label. Assume common values across drugs and equal operating costs for the two rules. The [classification cutoff](../../reference/time-split/README.md#rules) remains 0.5; changing the hypothetical cost does not change any call.

The two fixed rules apply to the same 3,390 observations: 1,729 with resistant and 1,661 with susceptible lab labels. The table gives net benefit per observation.

| Review rule | Lab-resistant flags | Lab-susceptible flags | Net benefit |
| --- | ---: | ---: | --- |
| Earlier only | 1,121 | 209 | `(1121 - 209w) / 3390` |
| Mixed dates | 1,173 | 158 | `(1173 - 158w) / 3390` |
| Review all | 1,729 | 1,661 | `(1729 - 1661w) / 3390` |
| Review none | 0 | 0 | `0` |

The [public arm totals](../../reference/time-split/arms.tsv) give a mixed-minus-earlier difference of `(52 + 51w) / 3390`. It is positive for every common nonnegative `w`. Mixed dates exceed both defaults when `556/1503 < w < 1173/158`, approximately 0.370 to 7.424; equality ties the corresponding default.

This is retrospective arithmetic on archive labels. No review decision or patient outcome was measured. A genome can count under several drugs; uncertainty across studies needs paired study-level contrasts. A real review cost needs evidence about its incremental benefit and harm in the intended clinic.

<a id="measured-diagnostic-impact"></a>

In [FAMOUS-NSTEMI (Table 3)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4291317/#EHU338TB3), 350 patients with a recent non-ST-elevation heart attack were randomized at six UK hospitals. Both groups had fractional flow reserve measured, a test of how much a coronary narrowing limits blood flow. Clinicians saw the result with management guidance, or used usual angiographic care with the result concealed.

During the index admission, medical treatment without a procedure to restore blood flow was chosen for 40 of 176 patients (22.7%) with disclosure and 23 of 174 (13.2%) with concealment: +9.5 pp, with a reported 95% confidence interval of +1.4 to +17.7 pp. The table retains all assigned patients, including decisions that did not follow the assigned strategy; 171 of 176 and 173 of 174 followed it, respectively.

The trial recorded too few cardiac events over 12 months to establish a patient health benefit. GRM's flags are observed model outputs; the reviews and their assigned values above are hypothetical. No actual GRM reviews or patient outcomes were measured.

</details>

<a id="surv-t11-unanswered-tests"></a>

<details open>
<summary>Recall including unanswered tests</summary>

[Badertscher et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9043399/#fig1) studied 319 consecutive cardiology patients in Basel. A simultaneous 12-lead electrocardiogram, read by cardiologists, identified atrial fibrillation (AF) in 34 patients and no AF in 285. Figure 1 gives the automated watch results:

| Watch result | Reference AF | Reference no AF |
| --- | ---: | ---: |
| AF detected | 19 | 3 |
| Negative call | 6 | 247 |
| No automated call | 9 | 35 |
| All patients | 34 | 285 |

Sensitivity among classified recordings was 19/25 (76.0%). Among all 34 confirmed cases, the watch detected 19/34 (55.9%). The nine cases without an automated call were not negative calls. Across both reference classes, the algorithm gave no classification for 44 recordings. The study also had cardiologists interpret the recordings, a separate step from automated classification. These are patient counts from one clinical study.

PIOPED II shows why counting unreadable tests still leaves a separate question about missing reference diagnoses. CT angiography detected pulmonary embolism in 150 of 181 confirmed cases with readable scans (82.9%). Including the 11 confirmed cases with inconclusive scans gives 150 detections among 192 confirmed cases (78.1%). Of the 1,090 enrolled patients, 238 lacked a reference diagnosis and another 28 did not undergo CT. The two fractions describe patients with a reference diagnosis who underwent CT. [Stein et al., Figure 1 and Tables 3 and 4](https://www.nejm.org/doi/10.1056/NEJMoa052367)

In GRM's [shared pilot comparison](#archive-method-coverage), lasso detected 575 of 693 lab-resistant genome-and-drug observations (83.0%) and called the other 118 susceptible. All 693 resistant and 1,423 susceptible observations received calls, so both ways of counting give the same recall. The four drugs were cefazolin, cefpodoxime, cephalothin and levofloxacin. Of the 3,378 scored genome-and-drug observations, 1,140 had no usable lab call and 122 had only an intermediate result. The number of resistant observations among those without a usable lab call is unknown. The four-drug table therefore supports recall among verified resistant observations only. [Label definitions](../../reference/other-database/plan/PLAN.md#4-labels)

The [public table](../../reference/other-database/datasets.tsv) contains 11 pilot lasso rows; four meet the [comparison rule](../other-database-test.md#rule). Among the 25 pilot drug datasets eligible for the rule-based model, 21 have no lasso row and account for 7,218 lab-resistant observations. All 377 published dataset-and-model rows have zero `null_calls`. That field [counts missing model calls on observed R/S labels](../../scripts/other-database/record.py); it does not count absent dataset rows. Attributing an absent row to failed test attempts requires an attempt record. A genome can count under more than one drug.

For [Q04](#independent-clinical-evaluation), define eligible specimens before counting results. Within each reference class, record resistant calls, susceptible calls, attempted tests with no answer and tests not attempted. Report drug coverage and any second-reader results separately. Eligible reference-positive cases without an answer remain in the all-case denominator. [T08](#surv-t08-selective-verification) addresses missing reference outcomes.

</details>

## Sources

[Hu et al., 2024, *Assessing computational predictions of antimicrobial resistance phenotypes from microbial genomes*](https://doi.org/10.1093/bib/bbae206) provides the published comparison of evaluation partitions. [McNemar, 1947](https://doi.org/10.1007/BF02295996) provides the paired-proportion context. [WHO's 2023 GLASS manual](https://www.who.int/publications/i/item/9789240076600) and its [surveillance-capacity definitions](https://www.who.int/data/gho/data/themes/topics/global-antimicrobial-resistance-surveillance-system-glass/national-antimicrobial-resistance-amr-surveillance-systems-capacity) provide the surveillance and performing-lab context. [CDC's direct-standardization definition](https://www.cdc.gov/nchs/hus/sources-definitions/age-adjustment.htm) supplies the fixed-weight principle.

These sources support the named methods and their limits. They do not establish which susceptibility-testing methods the labs behind GRM's observations used. That requires an explicit account from each relevant study or laboratory. The catalog makes no claim that a laboratory used an assay because a manual describes it.
