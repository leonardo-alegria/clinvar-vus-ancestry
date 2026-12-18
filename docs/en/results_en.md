# Results

**Conventions.** Unless stated otherwise, all results refer to the 0.1–1% maximum-AF band and to the corrected group definition. ORs are Mantel-Haenszel odds ratios for VUS versus B/LB, for each group versus NFE, with strata defined by laboratory × consequence × maximum-AF sub-band. Values in brackets are 95% CIs from the gene-level bootstrap. "Excess" means an OR above 1.

## 1. Data analyzed

Of the 4,098,952 autosomal SNVs in ClinVar (November 2026), 2,579,524 in 17,556 genes have a PASS record in gnomAD v4.1 exomes and sufficient coverage; 2,298,022 remain under the corrected group definition. The main band contains 320,157 VUS or B/LB submissions on 111,693 variants from 542 laboratories.

At equal frequency in their own group, NFE-max variants have been observed many more times in gnomAD than variants of the other groups (Table 1). This reflects the sample sizes of gnomAD v4.1 exomes: about 556,000 NFE individuals, compared with 43,000 SAS, 22,000 AMR, 20,000 EAS and 17,000 AFR. NFE-max variants also have more submissions in ClinVar: 4.2 VUS or B/LB submissions on average, compared with 2.5–2.8 in the other groups.

**Table 1.** Submissions in the 0.1–1% band by maximum-AF group. Global AF, alleles and homozygotes are medians per submission.

| | NFE | AMR | AFR | EAS | SAS |
|---|---:|---:|---:|---:|---:|
| VUS or B/LB submissions | 58,661 | 24,028 | 131,928 | 51,498 | 54,042 |
| VUS, unadjusted | 21.0% | 28.5% | 23.3% | 30.3% | 23.7% |
| Global AF | 0.22% | 0.011% | 0.011% | 0.010% | 0.022% |
| Alleles observed in gnomAD | 3,256 | 165 | 159 | 147 | 312 |
| Observed homozygotes | 6 | 0 | 0 | 0 | 3 |
| Submissions with at least one observed homozygote | 93.3% | 49.6% | 41.5% | 46.4% | 87.6% |

## 2. The definition of the reference group changes the size of the excess (Figure 1)

The previous definition chose the maximum-AF group among 5 of the 8 gnomAD groups. Under it, 41.3% of the submissions assigned to NFE concerned variants even more frequent in another group: FIN in 20.7% of submissions, ASJ in 13.3% and MID in 7.4%.

These variants are almost always benign. Only 8.5% of submissions are VUS when the variant is more frequent in FIN, 11.1% when it is more frequent in ASJ and 12.5% when it is more frequent in MID, compared with 21.0% for the rest of NFE. The problem is smaller in the other groups: it affects 31.4% of AMR submissions, 20.9% of SAS, 3.4% of AFR and 3.2% of EAS.

These variants are classified by their highest frequency, not by their NFE frequency. Their true maximum AF is about 2.2 times their NFE AF (median 0.84% versus 0.34%), and 41.4% exceed 1%. At equal NFE AF, within laboratory, consequence and sub-band, their odds of VUS are less than half those of the rest of NFE: 0.43 [0.39–0.47]. Also matching observed homozygotes changes this little: 0.50 [0.45–0.54]. At equal true maximum AF, the difference disappears: 1.19 [1.08–1.36], and 0.94 [0.84–1.07] with homozygotes. This comparison uses only 43.5% of these submissions, because those with a maximum AF of 1% or more have no NFE-max counterpart in the band. These variants have not been submitted more often (median of 7 submissions per variant, versus 8). For them, gnomAD's `grpmax` is almost always NFE: in 94.9% of submissions of variants most frequent in FIN and in 76.5% of those most frequent in ASJ.

Correcting the definition lowers the OR in all four groups (Table 2). The corrected definition requires the maximum frequency across the 8 groups to lie in one of the five groups compared. The OR falls from 1.95 to 1.47 in AFR, from 2.12 to 1.67 in EAS, from 1.37 to 1.17 in SAS and from 1.20 to 1.07 in AMR. gnomAD's `grpmax`, which does not consider FIN or ASJ, gives values similar to those of the previous definition.

**Table 2.** Within-laboratory OR for VUS versus NFE under six definitions of the group and of the frequency.

| Definition | Submissions | AMR | AFR | EAS | SAS |
|---|---:|---|---|---|---|
| 1. Maximum across 5 groups (previous) | 393,054 | 1.20 [1.12–1.29] | 1.95 [1.83–2.07] | 2.12 [2.01–2.25] | 1.37 [1.30–1.46] |
| 2. gnomAD `grpmax` | 359,809 | 1.29 [1.20–1.39] | 1.87 [1.78–2.00] | 2.05 [1.93–2.16] | 1.40 [1.32–1.48] |
| **3. Maximum across the 8 groups (main)** | **320,157** | **1.07 [0.99–1.15]** | **1.47 [1.38–1.57]** | **1.67 [1.57–1.78]** | **1.17 [1.09–1.24]** |
| 4. Maximum FAF95 | 335,467 | 1.07 [0.98–1.16] | 1.52 [1.44–1.63] | 1.86 [1.76–1.98] | 1.24 [1.16–1.32] |
| 5. Maximum FAF95 and maximum across the 8 groups | 289,728 | 0.87 [0.79–0.95] | 1.18 [1.12–1.26] | 1.50 [1.41–1.60] | 1.02 [0.94–1.08] |
| 6. Strict: in addition, AF <0.1% in FIN, ASJ and MID | 265,110 | 0.94 [0.86–1.02] | 1.25 [1.16–1.34] | 1.30 [1.20–1.40] | 1.04 [0.96–1.11] |

*Row 3 with 1,000 bootstrap replicates; the others with 500.*

In AFR and EAS the excess withstands the change of definition: it appears under all six. The lowest values are 1.18 [1.12–1.26] in AFR, under definition 5, and 1.30 [1.20–1.40] in EAS, under definition 6. In AMR and SAS, under definitions 5 and 6 the interval includes 1 or lies below it.

Two definitions are deliberately harsh. Definition 6 removes almost half of the NFE-max variants, because European populations share variants with one another. FAF95 (definitions 4 and 5) lowers the frequency more in the groups with smaller samples.

## 3. Excess of VUS within the same laboratory

**Main result.** Within the same laboratory, and at equal consequence and maximum-AF sub-band, submissions for AFR-max or EAS-max variants are VUS more often than those for NFE-max variants (Table 3): OR 1.47 [1.38–1.57] in AFR and 1.67 [1.57–1.78] in EAS. SAS shows a smaller excess, 1.17 [1.09–1.24], which does not withstand the change of definition (section 2), and AMR shows none, 1.07 [0.99–1.15].

**Table 3.** OR for VUS versus NFE per submission, with different stratifications and subsets.

| Strata or subset | AMR | AFR | EAS | SAS |
|---|---|---|---|---|
| consequence × sub-band | 1.08 [1.01–1.15] | 1.51 [1.43–1.59] | 1.78 [1.69–1.88] | 1.16 [1.08–1.23] |
| **laboratory × consequence × sub-band (main)** | **1.07 [0.99–1.15]** | **1.47 [1.38–1.57]** | **1.67 [1.57–1.78]** | **1.17 [1.09–1.24]** |
| + 5-year period of last evaluation | 1.05 [0.97–1.13] | 1.39 [1.30–1.48] | 1.55 [1.45–1.65] | 1.07 [0.99–1.13] |
| clinical testing only | 1.08 [1.00–1.17] | 1.50 [1.41–1.60] | 1.66 [1.55–1.77] | 1.17 [1.08–1.25] |
| variants with a single submission | 0.97 [0.80–1.20] | 0.96 [0.82–1.11] | 1.26 [1.08–1.47] | 0.94 [0.80–1.11] |
| variants with two or more submissions | 1.07 [0.98–1.16] | 1.47 [1.38–1.58] | 1.61 [1.51–1.73] | 1.17 [1.09–1.25] |

*1,000 bootstrap replicates.*

**In AFR the excess depends on matching frequency and consequence.** Within the same laboratory but without that adjustment, the ORs are as follows (analytic 95% CIs, narrower than the bootstrap ones):

| | AMR | AFR | EAS | SAS |
|---|---|---|---|---|
| OR without matching frequency or consequence | 1.43 [1.37–1.50] | 0.99 [0.97–1.02] | 1.41 [1.36–1.46] | 1.08 [1.04–1.11] |

Without adjustment the AFR and NFE rates are similar because AFR submissions are weighted toward the higher frequencies, where VUS are less common: AFR has 26.5% of its submissions in the highest sub-band (0.56–1%), compared with 18.9% for NFE. It also has fewer missense submissions (49.5% versus 54.1%). Within each sub-band, AFR has more VUS than NFE in all four; from the lowest sub-band to the highest, 43.0% versus 36.7%, 25.5% versus 22.6%, 15.2% versus 11.3%, and 9.5% versus 5.4%. EAS shows an excess with and without adjustment. In AMR, the unadjusted excess arises because 49% of its submissions lie in the lowest sub-band, where VUS are more common; it disappears with adjustment.

**Robustness checks.** No variant in the band has AN = 0 in any of the 8 groups. Requiring in all 8 groups an AN of at least 80% of the maximum gives ORs of 1.05 (AMR), 1.45 (AFR), 1.65 (EAS) and 1.15 (SAS). The within-laboratory OR is above 1 on 22 of the 22 chromosomes in AFR, on 21 in EAS, on 16 in SAS and on 11 in AMR. Among variants with a single submission there is no excess in AFR, AMR or SAS, but there is one in EAS: 1.26 [1.08–1.47]. Of these variants, 57% entered ClinVar in 2024 or later (section 7).

**Band of 0.01–0.1%.** The within-laboratory excess is small in all four groups: AMR 1.21 [1.15–1.26], AFR 1.25 [1.19–1.32], EAS 1.12 [1.06–1.18] and SAS 1.14 [1.08–1.20].

## 4. Additional controls

Each control was added to the strata of the main analysis (500 bootstrap replicates).

**Gene.** With gene inside the strata, only 6–8% of submissions fall in strata containing both groups. We therefore used a logistic model with gene as an additive fixed effect (Methods, section 4.3), which uses 65–77% of the submissions in each comparison. Without gene, the model almost exactly reproduces the main analysis: AMR 1.07, AFR 1.49, EAS 1.69 and SAS 1.17, versus 1.07, 1.47, 1.67 and 1.17. With gene, the excess does not disappear (95% CI robust to clustering by gene):

- AFR: 1.73 [1.62–1.85].
- EAS: 2.19 [2.02–2.37].
- SAS: 1.43 [1.31–1.56].
- AMR: 1.28 [1.15–1.41].

The OR rises, but mainly because it is non-collapsible: conditioning on a strong predictor such as gene moves it away from 1 even without confounding. In percentage points of "excess" VUS, the excess in AFR and EAS is the same with and without gene: 3.1 versus 3.2 in AFR and 6.0 versus 5.7 in EAS. In AMR and SAS it rises somewhat (from 0.7 to 1.6 and from 1.4 to 2.1 points), because their submissions lie in genes with slightly fewer VUS than those of NFE.

**Number of submissions for the variant.** This is the control that reduces the OR most: AFR 1.17 [1.09–1.28], EAS 1.28 [1.18–1.38], SAS 0.97 [0.89–1.04] and AMR 0.88 [0.81–0.97]. The number of submissions depends partly on the classification itself, so this adjustment conditions on something downstream of the outcome.

**Gene and number of submissions together.** In the additive model, the number of submissions reduces the excess much less within gene than without it: AFR 1.69 [1.55–1.84], EAS 1.58 [1.42–1.76], SAS 1.45 [1.31–1.61] and AMR 1.22 [1.08–1.39].

**Gene type and expert panel.** Neither changes the result:

| Subset | AFR | EAS |
|---|---|---|
| Genes with at least 10 pathogenic SNVs in ClinVar | 1.53 [1.42–1.65] | 1.72 [1.59–1.86] |
| Remaining genes | 1.22 [1.10–1.36] | 1.46 [1.32–1.63] |
| Without variants reviewed by an expert panel | 1.45 [1.37–1.56] | 1.66 [1.56–1.76] |

## 5. Frequency and observed homozygotes (Figure 2)

In all groups, more observed homozygotes go together with fewer VUS. Without adjustment, 39.5% of NFE submissions are VUS for variants with no homozygotes, and 8.1% for variants with 10 or more. NFE-max variants have many more homozygotes (Table 1).

**Some ways of matching the counts leave no one to compare with.** This applies to global AF, expected homozygotes and the number of alleles. Adding them to the strata yields ORs of 0.4–0.6, but in the AFR comparison only 13–16% of AFR and NFE submissions fall in strata containing both groups, and in the EAS comparison 14–21%. When the number of alleles is matched in finer detail, fewer than 0.5% of AFR and EAS submissions have an NFE match. The group sample size (AN) does not overlap at all: 1.07–1.11 million in NFE, compared with 31,000–86,000 in the other groups. These ORs are not estimates of the effect and are not presented.

**Observed homozygotes do leave submissions to compare (Table 4).** At equal frequency and homozygotes, no excess remains in EAS (1.03, on average; by gene type, see below) or in SAS (1.02). In AFR a remainder of 1.15–1.21 persists, with an interval that excludes 1, but it depends on how the matches are weighted: if each AFR submission is compared with its NFE matches, the VUS rates are 35.5% and 34.6%, OR 1.04 [0.91–1.19]. In AMR, the OR falls below 1 with exact matching (0.88).

**Table 4.** OR for VUS versus NFE when matching frequency and observed homozygotes (gnomAD v4.1).

| Method | Group submissions with an NFE match | AMR | AFR | EAS | SAS |
|---|---|---|---|---|---|
| Usual strata | AFR 99%, EAS 98% | 1.07 [0.99–1.15] | 1.47 [1.38–1.57] | 1.67 [1.57–1.78] | 1.17 [1.09–1.24] |
| + homozygotes in 4 bins | AFR 59%, EAS 69% | 0.83 [0.74–0.92] | 1.09 [0.99–1.19] | 0.98 [0.87–1.09] | 1.01 [0.95–1.08] |
| **Exact matching: fine AF and exact homozygote class** | AMR 73.2%, AFR 41.5%, EAS 51.0%, SAS 68.2% | **0.88 [0.78–0.97]** | **1.21 [1.10–1.35]** | **1.03 [0.90–1.14]** | **1.02 [0.95–1.09]** |
| **Overlap weighting with homozygotes** | effective sample size: AMR 14,211, AFR 20,953, EAS 15,847, SAS 33,756 | **0.96 [0.88–1.04]** | **1.15 [1.05–1.24]** | **1.03 [0.94–1.12]** | **1.02 [0.96–1.09]** |

*200 bootstrap replicates for Mantel-Haenszel ORs, 500 for weighted ORs. The first row is the main analysis, with the 95% CIs of Table 3 (1,000 replicates).*

**Matching homozygotes does not match everything else.** At equal maximum AF and homozygotes, NFE-max variants still have many more observed alleles (standardized mean difference of −4) and more ClinVar submissions (−0.45 in AFR). This analysis does not separate which of these counts weighs on classification.

**Within the same gene, homozygotes still absorb the excess.** In the model of section 4, with gene as a fixed effect and homozygotes in the strata:

- AFR: 1.07 [0.96–1.20].
- EAS: 1.06 [0.93–1.21].
- SAS: 1.16 [1.05–1.27].
- AMR: 0.84 [0.72–0.97].

With the number of submissions instead of homozygotes, AFR stays at 1.69 and EAS at 1.58 (section 4). If homozygotes enter as an additive effect, rather than crossed with the strata, a remainder of 1.14–1.16 persists in AFR, EAS and SAS. The total number of observed alleles still cannot be separated from homozygotes.

**Homozygotes absorb the excess in recessive genes, not in dominant ones.** Genes were split by mode of inheritance according to GenCC (Methods, section 4.3), and within each type the comparison was repeated with and without homozygotes in the strata:

| Genes according to GenCC | AFR: usual strata | AFR: + homozygotes | EAS: usual strata | EAS: + homozygotes |
|---|---|---|---|---|
| Recessive only (2,395 genes) | 1.61 [1.48–1.76] | 0.95 [0.84–1.10] | 1.57 [1.43–1.72] | 0.67 [0.59–0.77] |
| Dominant only (1,296) | 1.81 [1.59–2.14] | 1.57 [1.18–2.17] | 3.33 [2.81–3.99] | 2.83 [2.10–3.96] |
| Both (651) | 1.53 [1.36–1.77] | 1.23 [1.00–1.53] | 1.80 [1.59–2.07] | 1.18 [0.97–1.42] |
| No data (8,904) | 1.01 [0.88–1.16] | 0.72 [0.59–0.92] | 1.40 [1.21–1.58] | 0.80 [0.62–0.98] |

*200 bootstrap replicates. With all genes, the same calculation reproduces the ORs of the first two rows of Table 4.*

- **How much homozygotes absorb:** the ratio of the OR with homozygotes to the OR without them is lower in recessive than in dominant genes. Comparing these ratios gives 0.69 [0.52–0.86] in AFR, 0.50 [0.39–0.65] in EAS and 0.81 [0.72–0.88] in SAS. In AMR, 0.82 [0.65–1.07].
- **In percentage points of "excess" VUS:** in recessive genes, the excess goes from 3.7 to −2.0 in AFR and from 4.0 to −3.1 in EAS. In dominant genes, from 2.2 to 1.0 and from 6.7 to 5.8. In dominant genes the VUS rate is low: 6.0% in NFE.
- **So the "no excess in EAS" of Table 4 is an average:** in recessive genes the adjustment overshoots, and in dominant genes it leaves almost all of the excess.
- **A few genes do not drive it:** without the 10 genes with the most submissions in the group, dominant genes give EAS 3.28 and AFR 1.76.
- **Less overlap in dominant genes:** with homozygotes, 25% of their AFR submissions and 37% of their EAS submissions fall in strata containing both groups, compared with 49% and 58% in recessive genes.
- **With GenCC's "Supportive" assertions** the pattern is the same.

**Homozygotes have an effect of their own, but a modest one.** Each group was compared with itself, at equal laboratory, consequence, maximum-AF sub-band and global-AF sub-band. Variants without observed homozygotes are VUS somewhat more often: OR 1.17 [1.11–1.22] overall, ranging by group from 1.08 in AFR to 1.39 in SAS.

**Whether the variant has been seen in Europeans also matters.** Each group was compared with itself, at equal laboratory, consequence, sub-band and homozygotes in the group itself. Variants absent from NFE are VUS more often:

| Group | OR [95% CI] | Group submissions with the variant absent from NFE |
|---|---|---:|
| AFR | 1.18 [1.12–1.25] | 14% |
| EAS | 1.53 [1.44–1.62] | 24% |
| AMR | 1.12 [1.02–1.24] | 23% |
| SAS | 1.12 [1.02–1.22] | 11% |

## 6. Homozygotes visible in each gnomAD version (Figure 3)

The gnomAD versions used date from 2018–2019 (v2.1.1), October 2020 (v3.1) and November 2023 (v4).

**The NFE advantage in homozygotes already existed before v4, although it was smaller.** Band submissions whose variant had at least one observed homozygote:

| Group | Alleles (median), v2.1.1 → v4.1 | v2.1.1 | v2.1.1 + v3.1 | v4.1 |
|---|---|---:|---:|---:|
| NFE | 317 → 3,256 | 52.5% | 64.3% | 93.3% |
| SAS | 94 → 312 | 57.0% | 61.1% | 87.6% |
| AMR | 94 → 165 | 34.8% | 42.0% | 49.6% |
| EAS | 52 → 147 | 21.4% | 26.4% | 46.4% |
| AFR | 59 → 159 | 19.4% | 40.5% | 41.5% |

In v2.1.1, SAS had as many homozygotes as NFE. The v3.1 genomes helped AFR above all.

**In classifications made before gnomAD v4, contemporaneous homozygotes explain between half and three quarters of the AFR and EAS excess** (on the log scale; Table 5). These are the 148,140 submissions last evaluated up to 2023. The OR falls from 1.37 to 1.11–1.15 in AFR and from 1.62 to 1.12–1.27 in EAS. The comparison is clean: with the strata, 93–96% of AFR and EAS submissions have an NFE match. A remainder persists, with an interval that excludes 1. In SAS the homozygotes explain nothing, because at that time SAS had as many homozygotes as NFE.

**Table 5.** Classifications last evaluated up to 2023. OR for VUS versus NFE when adding the homozygotes of each gnomAD version.

| Method and count | AMR | AFR | EAS | SAS |
|---|---|---|---|---|
| Strata, no count | 1.08 [0.99–1.20] | 1.37 [1.29–1.47] | 1.62 [1.50–1.72] | 1.19 [1.11–1.29] |
| Strata + v2.1.1 homozygotes | 1.04 [0.95–1.15] | 1.11 [1.04–1.19] | 1.25 [1.14–1.33] | 1.24 [1.15–1.33] |
| Strata + v2.1.1 and v3.1 homozygotes | 0.98 [0.90–1.09] | 1.12 [1.05–1.20] | 1.12 [1.03–1.20] | 1.15 [1.07–1.24] |
| Strata + v4.1 homozygotes (later) | 0.84 [0.75–0.98] | 1.04 [0.93–1.15] | 0.96 [0.84–1.07] | 1.02 [0.95–1.11] |
| Exact matching + v2.1.1 homozygotes | 1.05 [0.95–1.15] | 1.15 [1.07–1.24] | 1.27 [1.16–1.35] | 1.21 [1.12–1.30] |
| Exact matching + v2.1.1 and v3.1 homozygotes | 0.98 [0.88–1.08] | 1.15 [1.06–1.23] | 1.13 [1.03–1.22] | 1.13 [1.04–1.22] |

The share of each group's submissions with an NFE match was 93–97% for the strata with contemporaneous counts, 51–85% for the strata with v4.1 counts, and 79–89% for exact matching with contemporaneous counts.

**The v4.1 count absorbs too much.** In classifications made before it existed, it brings the ORs of AFR, EAS and SAS to 0.96–1.04, and that of AMR to 0.84. It works as an indicator of how many times the variant has been observed, not as the evidence the laboratory had in front of it.

**By period of last evaluation,** without a count and with the count current in each period:

| Last evaluation | Submissions | Count added | AFR | EAS |
|---|---:|---|---|---|
| Up to 2018 | 54,017 | v2.1.1 | 1.35 → 1.15 [1.01–1.28] | 1.52 → 1.23 [1.10–1.36] |
| 2019–2020 | 33,179 | v2.1.1 | 1.80 → 1.33 [1.11–1.67] | 1.98 → 1.48 [1.20–1.85] |
| 2021–2023 | 60,944 | v2.1.1 + v3.1 | 1.29 → 1.05 [0.97–1.16] | 1.45 → 1.03 [0.91–1.13] |
| From 2024 | 148,954 | v4.1 | 1.38 → 0.97 [0.86–1.10] | 1.55 → 0.93 [0.81–1.04] |

From 2021 onward, with the current count, no significant excess remains in AFR or EAS.

**With contemporaneous frequencies the excess does not decrease.** If the group and the band are also defined with gnomAD v2.1.1, the ORs are 1.78 [1.68–1.88] in AFR, 1.91 [1.80–2.06] in EAS, 1.46 in SAS and 1.47 in AMR. The v2.1.1 frequencies are noisier in the non-European groups, so this result only rules out the excess being an artifact of using today's frequencies.

## 7. First submission of each variant and year of entry into ClinVar (Figure 4)

The first submission is the submission for each variant with the earliest creation date. A first submission is classified "blind" when it was last evaluated before the variant's second submission was created; this applies to 60% of the first submissions of variants with several.

**The excess is already present in the first submission** (Table 6): 1.31 [1.22–1.41] in AFR and 1.52 [1.39–1.65] in EAS. It is larger when that first submission was classified "blind": 1.56 in AFR and 1.81 in EAS. Later submissions repeat the class of the first in 75–80% of cases, equally in all groups.

**Table 6.** OR for VUS versus NFE by submission order.

| Submissions | AMR | AFR | EAS | SAS |
|---|---|---|---|---|
| All | 1.07 [0.99–1.15] | 1.47 [1.38–1.57] | 1.67 [1.57–1.78] | 1.17 [1.09–1.24] |
| **First submission of each variant** (110,485 variants) | 0.96 [0.86–1.07] | **1.31 [1.22–1.41]** | **1.52 [1.39–1.65]** | 1.09 [0.98–1.19] |
| First submission of variants with several | 0.95 [0.84–1.07] | 1.42 [1.28–1.57] | 1.54 [1.38–1.67] | 1.12 [1.01–1.22] |
| — classified "blind" | 1.15 [0.98–1.34] | 1.56 [1.42–1.79] | 1.81 [1.60–2.07] | 1.32 [1.19–1.52] |
| — re-evaluated when other submissions already existed | 0.62 [0.50–0.73] | 1.01 [0.85–1.14] | 0.89 [0.76–1.07] | 0.62 [0.50–0.73] |
| Variants with a single submission | 0.99 [0.82–1.19] | 0.97 [0.85–1.15] | 1.25 [1.09–1.47] | 0.95 [0.81–1.11] |
| Submissions after the first | 1.10 [1.00–1.20] | 1.48 [1.39–1.61] | 1.64 [1.49–1.76] | 1.18 [1.09–1.28] |

*200 bootstrap replicates. The "All" row is the main analysis, with the 95% CIs of Table 3 (1,000 replicates).*

**Caution with "blind" versus "re-evaluated".** Whether a submission is re-evaluated depends on its class: re-evaluated submissions are VUS in 11–18% of cases, those not re-evaluated in 27–40%.

**The excess is concentrated in variants that entered ClinVar up to 2021** (Table 7). In AFR, the first-submission OR is 1.48 for variants that entered up to 2018 and 1.25 for those that entered in 2019–2021; it falls to 0.90 and 0.88 for those that entered later. In EAS it holds up to 2023 (1.37); for variants that entered from 2024 onward it is 0.97, with a wide interval (0.76–1.20). In SAS it appears only in variants that entered up to 2018.

**Table 7.** OR for the first submission (with 95% CI) and for all submissions of those variants, by the year the variant entered ClinVar.

| Entry | Variants | AMR | AFR | EAS | SAS |
|---|---:|---|---|---|---|
| Up to 2018 | 27,179 | 1.12 [0.94–1.31] → 1.05 | 1.48 [1.31–1.69] → 1.37 | 1.56 [1.37–1.74] → 1.47 | 1.33 [1.20–1.51] → 1.16 |
| 2019–2021 | 30,645 | 1.08 [0.86–1.39] → 0.93 | 1.25 [1.04–1.51] → 1.27 | 1.31 [1.09–1.58] → 1.47 | 1.03 [0.81–1.28] → 0.95 |
| 2022–2023 | 20,093 | 0.79 [0.60–0.96] → 0.86 | 0.90 [0.71–1.13] → 1.11 | 1.37 [1.12–1.59] → 1.48 | 0.83 [0.65–1.03] → 0.92 |
| From 2024 | 32,371 | 0.68 [0.52–0.89] → 0.73 | 0.88 [0.69–1.09] → 0.99 | 0.97 [0.76–1.20] → 1.11 | 0.75 [0.57–0.94] → 0.76 |

*200 bootstrap replicates.*

**In older variants the excess persists today.** Among submissions created from 2024 onward for variants that entered up to 2021, the OR is 1.50 [1.33–1.66] in AFR and 1.82 [1.65–2.07] in EAS. The same holds for evaluations from 2024 onward of variants that entered up to 2018 (AFR 1.30 [1.13–1.47]; EAS 1.53 [1.34–1.75]) and in 2019–2021 (AFR 1.52 [1.25–1.87]; EAS 1.64 [1.32–1.98]). For variants that entered from 2022 onward there is no excess in those evaluations.

**Recent variants differ from older ones.** They have less European reference: from 2024 onward, 2,462 NFE-max variants entered ClinVar, compared with 14,196 AFR-max variants. They almost always have a single submission: 57% of variants with a single submission entered from 2024 onward, compared with 6% of those with several. Among older variants with a single submission there is no excess in AFR either, although data are sparse: 0.78 [0.48–1.38] for those that entered up to 2018 and 0.82 [0.60–1.10] for those that entered in 2019–2021. With these data, "entered recently" cannot be separated from "has a single submission".

## 8. Laboratories (Figure 5)

We analyzed the 20 laboratories with at least 2,000 submissions in the band, with the OR stratified by consequence × sub-band within each.

In EAS, the OR is above 1 in all 20 laboratories, and the 95% CI lies above 1 in 15. In AFR, the OR is above 1 in 15; the 95% CI lies above 1 in 13 and below 1 in none. In SAS, the 95% CI lies above 1 in 10 and below 1 in 3; in AMR, above 1 in 7 and below 1 in 2.

**In AFR, laboratory ORs range from 0.71 to 2.33.** Five laboratories have an OR below 1, none with an interval below 1; the one with the most submissions is PreventionGenetics, with 32,604 submissions and an OR of 0.98 [0.81–1.17]. The largest submitter, Labcorp Genetics (formerly Invitae), with 65,993 submissions, has an OR of 1.05 [0.94–1.17] in AFR. In EAS it does show an excess, 1.51 [1.34–1.68], and in AMR (0.68) and SAS (0.77) it lies below 1. Its band submissions are recent: the median year of last evaluation is 2025. Five laboratories have an OR of 2 or more:

| Laboratory | Submissions in the band | OR in AFR |
|---|---:|---|
| Blueprint Genetics | 32,025 | 2.03 [1.73–2.39] |
| GeneDx | 20,977 | 2.03 [1.75–2.35] |
| Natera, Inc. | 2,997 | 2.03 [1.49–2.85] |
| CeGaT | 19,777 | 2.23 [1.81–2.74] |
| Mayo Clinic Laboratories | 6,361 | 2.33 [1.95–2.83] |

*The values for every laboratory are given in the source data for Figure 5.*

**Relation to the weight of global frequency** (section 10). Seven laboratories were fitted separately in the two-frequency model. The two that follow the maximum AF almost exclusively (α of 0.96 and 0.92) are the two without an excess in AFR: Labcorp/Invitae and PreventionGenetics. This is a coincidence among 7 laboratories, not proof.

## 9. Sampling noise in the frequency (Figure S1)

**The problem.** In the groups with smaller samples, the observed AF is less precise. The median relative error in the band is 1.9% in NFE, compared with 7.6–11.9% in the other groups. When the maximum is taken, this noise tends to overestimate the frequency.

**Simulation result.** Noise explains between 0.01 and 0.03 of the OR in AFR and EAS. In AMR it explains about half of its 1.07.

| | AMR | AFR | EAS | SAS |
|---|---:|---:|---:|---:|
| Median relative error of the AF in the band | 11.9% | 10.6% | 10.8% | 7.6% |
| Observed OR | 1.07 | 1.47 | 1.67 | 1.17 |
| OR with twice the noise variance | 1.11 | 1.48 | 1.70 | 1.17 |
| **OR extrapolated to noise-free frequencies** | **1.03–1.04** | **1.45–1.48** | **1.64–1.65** | **1.17–1.18** |
| OR created by noise alone, with no real difference | 1.03 | 1.01 | 1.01 | 1.01 |

## 10. Weight of the maximum and the global frequency

**Model.** Logistic regression with laboratory, consequence and both frequencies, on 1,113,146 submissions with a maximum AF of 0.01–1%.

The weight of the maximum AF is α = 0.85 [0.84–0.86], and 0.90 [0.89–0.91] with FAF95. The global AF retains an effect of its own: at equal maximum AF, laboratory and consequence, a global AF 10 times lower multiplies the odds of VUS by 1.35 (b_glob = −0.30 [−0.32 to −0.28]); with FAF95, by 1.22. The effect is larger within each non-European group: comparing variants of the same group with the same frequency in it, a global AF 10 times lower multiplies the odds of VUS by 1.9 in AFR, 1.7 in EAS, 1.6 in SAS and 1.5 in AMR. It persists in recent evaluations: b_glob is −0.25 [−0.28 to −0.22] in 2023–2026.

**Differences between laboratories.** In the 7 laboratories fitted separately, α ranges from 0.68 (Ambry Genetics) to 0.96 (Labcorp/Invitae).

## 11. Magnitude

**Excess VUS submissions** are the VUS submissions observed minus those expected if each group had the NFE rate in the same stratum. Strata with fewer than 5 NFE submissions are not counted.

| Group | VUS submissions observed (strata covered) | Excess VUS [95% CI] | % of observed VUS |
|---|---:|---|---:|
| AFR | 29,587 | 4,516 [3,803 to 5,232] | 15.3 |
| EAS | 14,566 | 2,588 [2,195 to 3,019] | 17.8 |
| SAS | 12,101 | 488 [195 to 807] | 4.0 |
| AMR | 6,599 | 98 [−91 to 304] | 1.5 |
| **Total** | **62,853** | **7,690 [6,367 to 9,073]** | **12.2** |

These are submissions (variant × laboratory), not distinct variants. In the wider 0.01–1% band the total is 15,783 [12,524 to 19,666], 3.5% of observed VUS. The NFE rate is only the reference: the calculation does not say that these classifications are wrong.

**Expected per-person burden** (descriptive). We considered the alleles that a person carries at classified variants with an AF of 0.1–1% in their own group. Of those alleles, the share at VUS is 5.5% [5.3–5.8] in NFE, 16.3% [15.6–16.9] in AFR and 20.0% [19.2–20.7] in EAS. This is an expected value under Hardy-Weinberg equilibrium, not a count in people. It includes variants more frequent in FIN, ASJ or MID, so it does not estimate the excess of section 3.

## 12. Variant-level analysis (secondary)

We compared the aggregate ClinVar classification of each variant, VUS versus B/LB.

**Table 8.** Variants in the 0.1–1% band by group.

| Group | Variants | VUS | Difference from NFE, pp [95% CI] | OR by consequence × sub-band |
|---|---:|---:|---|---:|
| NFE | 10,899 | 22.3% | reference | |
| AMR | 7,110 | 33.9% | 11.6 [10.0–13.2] | 1.13 (q = 0.03) |
| AFR | 39,732 | 31.2% | 8.9 [7.6–10.2] | 2.48 |
| EAS | 17,330 | 34.8% | 12.6 [11.1–13.9] | 2.10 |
| SAS | 17,351 | 28.1% | 5.8 [4.4–7.3] | 1.09 (q = 0.09) |

*Unless indicated, q < 0.001 after Benjamini-Hochberg correction.*

Among missense variants, 43.1% are VUS in NFE, compared with 53.3–62.1% in the other groups. Among non-missense variants, only EAS shows an excess (5.3% versus 3.2%). The difference is positive on 22 of 22 chromosomes in AMR and EAS, and on 21 of 22 in AFR and SAS. Below a maximum AF of 0.1% there is no variant-level excess (ORs from 0.79 to 1.02); in the 0.01–0.1% band this measure and the within-laboratory measure (section 3) do not agree.

**Caution.** This measure excludes variants with conflicting classifications and those of "other" class, which make up 29% of NFE variants, compared with 18–22% in the other groups. If conflicting variants are counted together with VUS, the difference narrows: approximately 39% in NFE, compared with 40% in SAS, 42% in AFR and 46% in EAS and AMR. The submission-level analysis does not have this problem and is the main analysis.
