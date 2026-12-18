# Figure legends

**Definitions common to all figures.** Unless the legend states otherwise, the unit is the ClinVar submission (variant × laboratory) classified as VUS or as benign/likely benign (B/LB), and the outcome is VUS. The group is the gnomAD v4.1 (exomes) genetic ancestry group in which the variant has its maximum allele frequency (AF). Under the corrected definition, the maximum AF across the 8 gnomAD groups must lie in NFE, AMR, AFR, EAS or SAS; variants more frequent in FIN, ASJ or MID are excluded. The band is a maximum AF of 0.1–1%: 320,157 submissions on 111,693 variants from 542 laboratories (58,661 NFE, 131,928 AFR, 51,498 EAS, 54,042 SAS and 24,028 AMR). ORs are Mantel-Haenszel odds ratios for VUS versus B/LB, for each group versus NFE, with strata defined by laboratory × consequence × maximum-AF sub-band (quarter-decades: 0.100–0.178, 0.178–0.316, 0.316–0.562 and 0.562–1%). The 95% CIs are percentiles of a gene-level bootstrap: 1,000 replicates for the results of the main pipeline, 200 for the Mantel-Haenszel ORs of the additional analyses (Methods, section 5) and 500 for the weighted ORs. ORs are plotted on a log scale, with a vertical line at 1. Each series has its own marker shape as well as its own color; gray is reserved for the reference series or the previous definition. Labels are rounded to two decimals, with ties rounded up. Each figure has a source data file (CSV) with all the plotted values, unrounded.

## Figure 1. The size of the excess depends on how the maximum-frequency group is defined

Within-laboratory OR for VUS versus NFE in the 0.1–1% maximum-AF band, under four definitions of the group and of the frequency:

| Series | Definition | Submissions | Replicates |
|---|---|---:|---:|
| Gray | **Previous:** maximum AF chosen only among NFE, AMR, AFR, EAS and SAS | 393,054 | 500 |
| Blue (main) | **Corrected:** in addition, the maximum AF across the 8 groups lies in one of those five | 320,157 | 1,000 |
| Orange | **Corrected and strict:** in addition, AF <0.1% in FIN, ASJ and MID | 265,110 | 500 |
| Aqua | **Corrected with FAF95:** gnomAD's maximum filtering allele frequency (FAF95) instead of the observed AF | 289,728 | 500 |

The right-hand column gives the OR under the main definition. With the previous definition the excess was overestimated, because 41% of NFE submissions concern variants even more frequent in FIN, ASJ or MID, which are almost always benign. In AFR and EAS the excess appears under all four definitions; in AMR and SAS it is not robust. FAF95 lowers the frequency more in the groups with smaller samples, so its ORs (AFR 1.18; EAS 1.50) are a conservative sensitivity analysis, not a correction.

## Figure 2. When frequency and observed homozygotes are matched, the excess disappears in EAS and SAS, and a small remainder persists in AFR

OR for VUS versus NFE with three ways of matching the groups:

1. **Gray:** usual strata (laboratory × consequence × sub-band).
2. **Blue, exact matching:** cells of laboratory × consequence × maximum AF in 16 bins per decade × exact class of observed homozygotes in gnomAD v4.1. The 12 classes are 0, 1, 2, 3, 4, 5, 6–7, 8–10, 11–15, 16–25, 26–50 and ≥51. The OR is a Mantel-Haenszel OR over those cells.
3. **Orange, overlap weighting:** weights derived from a propensity score, estimated by logistic regression of group on laboratory and consequence; a cubic polynomial of log10 of the maximum AF, and the sub-band; and a cubic polynomial of log(1 + homozygotes) with indicators for 0, 1 and 2 homozygotes. Only laboratories with at least 20 submissions from each group are included; they retain 96–99% of each group's submissions.

The right-hand column gives the exact-matching OR and the share of the group's submissions that have an NFE match.

| | AMR | AFR | EAS | SAS |
|---|---|---|---|---|
| Group submissions with an NFE match | 73.2% | 41.5% | 51.0% | 68.2% |
| Effective sample size of the weighted group | 14,211 | 20,953 | 15,847 | 33,756 |

Matching that also equalizes the number of alleles is not shown. With it, fewer than 0.5% of AFR and EAS submissions have a match (with weights, the effective sample size falls to 158–285), so its ORs (0.45–0.68 in AFR and EAS) are not valid estimates; the sample sizes (AN) of NFE and of the other groups do not overlap. In AFR the remainder depends on the weighting: 1.21 with exact matching, 1.15 with weights, and 1.04 [0.91–1.19] when each AFR submission is compared with its NFE matches.

## Figure 3. The homozygotes visible in each gnomAD version explain a large part of the excess, but not all of it

**a.** Band submissions whose variant had at least one observed homozygote (summed over all gnomAD groups), by gnomAD version: v2.1.1 exomes (2018–2019); v2.1.1 exomes plus v3.1 genomes (2020), with the homozygotes of both summed; and v4.1 exomes (v4 released in November 2023). The gray line joins the first and the last version.

**b.** Classifications last evaluated up to 2023, before gnomAD v4: 148,140 submissions, of which 59,967 AFR, 25,302 EAS, 24,176 SAS and 11,429 AMR. The series show the OR for VUS versus NFE without a homozygote count, and after adding to the strata the homozygotes of each version in 4 bins (0, 1–2, 3–9, ≥10). The right-hand column gives the OR with the v2.1.1 + v3.1 counts. With contemporaneous counts, 93–97% of each group's submissions lie in strata containing NFE submissions; with v4.1 counts, 51–85%. The v4.1 counts are shown although they postdate these classifications: they absorb more of the excess than the contemporaneous counts, and they serve as an indicator of how many times the variant had been observed, not as the evidence the laboratory had in front of it. The v2.1.1 and v3.1 counts were obtained from the MyVariant.info API (hg38 coordinates) for 484,276 variants, and checked against the official gnomAD API in 200 random variants: 11,865 counts, zero differences.

## Figure 4. The excess is already present in the first submission of each variant and is concentrated in variants that entered ClinVar up to 2021

**a.** OR for VUS versus NFE in three sets of submissions:

| Series | Set |
|---|---|
| Gray | All submissions |
| Blue | Only the first submission of each variant, the one with the earliest creation date in ClinVar (110,485 variants) |
| Orange | Only first submissions last evaluated before the variant's second submission was created, that is, classified without being able to see others. They are 60% of the first submissions of variants with several |

**b.** By the year the variant entered ClinVar (the year its first submission was created): OR for the first submission (blue) and for all submissions of the same variants (gray). The four panels share the axis.

| Entry into ClinVar | Up to 2018 | 2019–2021 | 2022–2023 | From 2024 |
|---|---:|---:|---:|---:|
| Variants | 27,179 | 30,645 | 20,093 | 32,371 |

Creation dates were obtained from the NCBI API (E-utilities, VCV records) for the 61,252 band variants with several submissions (285,046 submissions); in 61,017 of the 61,033 comparable variants, the number of VUS or B/LB submissions matches the local table. ClinVar gives the current class of each submission, not the class it had on entry. Few NFE-max variants have entered since 2024 (2,462, compared with 14,196 AFR-max variants). Recent variants almost always have a single submission, so "entered recently" and "has a single submission" cannot be separated.

## Figure 5. Laboratories differ

OR for VUS versus NFE within each of the 20 laboratories with at least 2,000 submissions in the band, stratified by consequence × sub-band. AFR is on the left and EAS on the right, in the same order (from lowest to highest OR in AFR). The laboratory's submissions in the band are given in parentheses. Names are abbreviated from those in ClinVar, without merging affiliates. The gray line marks the OR with all laboratories (1.47 in AFR; 1.67 in EAS). In EAS, the OR is above 1 in all 20 laboratories and the 95% CI lies above 1 in 15. In AFR, the OR is above 1 in 15; the 95% CI lies above 1 in 13 and below 1 in none.

## Figure S1. Sampling noise in the frequency explains very little of the excess

Binomial noise of known size, λ times the real sampling variance, was added to the allele counts: AC′ ~ Binomial(AN/λ, AC/AN), with the real AN of each variant and group. In each replicate, the maximum-AF group, the FIN, ASJ and MID exclusion, the band and the sub-band were recomputed, and the OR was recalculated with the real classifications. The plot shows the mean of 20 replicates for λ = 0.5, 1, 1.5 and 2, as an OR relative to the observed one (λ = 0). The OR is extrapolated to λ = −1, which corresponds to noise-free frequencies, with a quadratic fit (curve and point) and a linear fit (point). The simulation covers 481,620 variants with an observed maximum AF of 0.02–5%, because noise can move them into or out of the band.

| | AMR | AFR | EAS | SAS |
|---|---|---|---|---|
| Observed OR | 1.07 | 1.47 | 1.67 | 1.17 |
| OR extrapolated to no noise | 1.03–1.04 | 1.45–1.48 | 1.64–1.65 | 1.17–1.18 |
