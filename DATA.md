# Inputs and limits of interpretation

The [reproduction instructions](REPRODUCE.md) identify the three original files by URL and SHA-256. The two CSV files and the DOCX must be obtained separately from their providers to reproduce the source calculations. This package contains software-generated plate-level summaries, derived verification targets, small example inputs and analytical results. It does not redistribute the three primary files.

## Recorded event ages

The two studies use separate files from the [CITP Data Portal](https://citpaging.org/portal/info). We acknowledge the portal and its funding through the NIH National Institute on Aging, Division of Aging Biology, grants U01 AG045844, U01 AG045864, U01 AG045829 and U24 AG056052. Please retain this acknowledgement when using these results.

- [Banse et al.](https://doi.org/10.1007/s11357-019-00108-9), [automated dataset](https://citpaging.org/portal/intervention/ALM_NP1_PG_RVL). We used the recorded event ages in days, the death and censoring flags and plate identifiers for 8,846 archived rows on 292 plates. The 15 explicit losses are conditional right-censoring inputs. The original article describes exclusions. The analysis does not establish how many animals were absent from the archive. A post hoc [calendar-field check](validation/calendar.json) examines the 16 plates lacking start and observation dates but retaining ages.
- [Lucanic et al.](https://doi.org/10.1038/ncomms14256), [manual baseline dataset](https://citpaging.org/portal/intervention/NatureComm_manual_baseline). Of 740 plates, 651 had one or more prior losses. The 89 eligible plates retained 3,143 registered events. One event per plate was replaced by a loss at day 10 among records with a later known death. Each resulting interval was compared with the original plate mean capped at 30 or 60 days. This engineered loss is a controlled check of reconstruction, with no model of why subjects disappear in natural follow-up.

The [masking plan](audit/MASK-PLAN.md) is preserved as written before opening the manual rows for this test. Its final sentence records the private status of that design stage. It is not a public preregistration. The author subsequently authorized release of the software and results. [Selection counts](validation/selection.json), [comparisons](validation/masking.csv) and [R verification](validation/r_mask.txt) use recorded ages and equal plate weights. Both datasets were accessed on 26 December 2026.

## Hypothetical interpretations of a published table

The four numerical inputs in [summary.json](validation/summary.json) are taken from Supplementary Table 1 of [Markovich, Sheng, Han and Xiao (2026)](https://doi.org/10.14814/phy2.71265), published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the two control and two pat-4 rows and derived new intervals and contrasts under two hypothetical reporting conventions. The source includes some deaths among exclusions and discusses replicate-based errors. Neither convention is established for these rows. The scenarios cannot support a claim of actual all-cause lifespan gain.

No result in this package establishes a treatment effect or population confidence level.
