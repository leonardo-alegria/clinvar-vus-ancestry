# Discussion

## 1. Summary of findings

**The main result.** Among variants with a frequency of 0.1–1% in the group where they are most common, those with that maximum in AFR or EAS are classified as VUS more often than those with it in NFE. The comparison is made within the same laboratory and at equal consequence and frequency sub-band: the OR is 1.47 [1.38–1.57] in AFR and 1.67 [1.57–1.78] in EAS. In SAS (1.17) and AMR (1.07) the excess is small or absent, and it does not withstand the change of definition.

**What has already been ruled out as an explanation.** Sampling noise in the frequency, which explains between 0.01 and 0.03 of the OR in AFR and EAS; the use of today's frequencies instead of those of each period; and laboratories copying one another, since the excess is already present in the first submission of each variant.

**What explains most of it:** how many times the variant had been observed. With the homozygotes visible in gnomAD at each period, between half and three quarters of the excess disappears.

**Where the excess lies:** in variants that entered ClinVar up to 2021, and it persists in them today.

## 2. How the reference group is defined changes the result

**The definition of the reference group matters a great deal.** If the maximum-frequency group is chosen only among the five continental groups, 41.3% of the submissions assigned to NFE concern variants even more frequent in Finnish, Ashkenazi Jewish or Middle Eastern individuals. These variants are almost always benign, so the reference looks more "resolved" than its frequency warrants. They are classified by their highest frequency, about 2.2 times their NFE frequency: at equal true maximum frequency, the difference disappears. Under that definition, the AFR and EAS ORs are 1.95 and 2.12; after the correction, 1.47 and 1.67.

**gnomAD's `grpmax` gives values similar to those of the previous definition** (1.87 and 2.05). It was designed for a different purpose: it excludes founder populations, because in them a pathogenic variant can become common through a founder effect [3,5,6]. For filtering variants, this makes sense. For comparing classification rates between groups, it leaves in the reference variants whose true frequency is higher than the one attributed to them.

**A methodological warning:** ancestry disparity analyses that define the group only among continental populations, or with `grpmax`, will overestimate the difference. Sharo et al. choose the maximum-frequency group only among the five continental groups of gnomAD v2.1 exomes, without Finnish or Ashkenazi Jewish individuals [13]. This is the same criterion that inflated the ORs in our data. We do not know how much it affects their question, which concerns reclassification rather than the proportion of VUS.

**Robustness.** The excess persists even under the two harshest definitions: the filtering allele frequency (FAF95), and the definition that additionally requires a frequency below 0.1% in FIN, ASJ and MID. Under them it stands at 1.18–1.25 in AFR and 1.30–1.50 in EAS.

## 3. Most of the excess goes together with how many times the variant has been observed

**At equal frequency, the number of observations is very different.** An NFE-max variant in this band has a median of 3,256 alleles observed in gnomAD v4.1, compared with 147–312 in the other groups. Of NFE submissions, 93.3% concern variants with at least one observed homozygote, compared with 41.5% in AFR and 46.4% in EAS. The cause is the sample size of each group, not the frequency.

**When observed homozygotes are matched, the excess disappears in EAS (1.03) and SAS (1.02).** In AFR a remainder of 1.04 to 1.21 persists, depending on how the matches are weighted.

**The most relevant test uses the homozygotes that existed when the classification was made.** For classifications that predate gnomAD v4, the analysis adds the v2.1.1 and v3.1 counts. The OR falls from 1.37 to 1.11–1.15 in AFR and from 1.62 to 1.12–1.27 in EAS. The comparison is clean: depending on the method, 79–97% of each group's submissions have an NFE match.

**SAS serves as a contrast.** In gnomAD v2.1.1 it had as many homozygotes as NFE (57.0% versus 52.5% of submissions with at least one), and its small excess in older classifications is not explained this way.

**What these data do not allow us to claim.** We do not know which criteria each laboratory applied in each submission. The homozygote count goes together with the total number of observed alleles, the number of ClinVar submissions and the global frequency. Matching one does not match the others, and the number of alleles cannot be matched between groups because the sample sizes do not overlap.

**Within the same gene, homozygotes and the number of submissions partly separate.** With gene as a fixed effect, matching homozygotes leaves AFR at 1.07 and EAS at 1.06, whereas matching the number of submissions leaves them at 1.69 and 1.58. So the excess does not seem to be merely a reflection of how many laboratories have classified the variant. In SAS, within gene, a small remainder persists (1.16).

**Homozygotes absorb the excess in recessive genes, not in dominant ones.** When genes are split by mode of inheritance according to GenCC [18], matching homozygotes removes the excess in recessive-only genes (AFR 0.95; EAS 0.67) but barely reduces it in dominant-only genes (AFR 1.57; EAS 2.83).

- **This fits the BS2 criterion,** which uses healthy homozygotes for recessive disorders and heterozygotes for dominant ones [1]. If homozygotes only indicated how many times the variant has been seen, matching them would absorb the same in both types of gene. That it absorbs the excess only in recessive genes suggests that they weigh as evidence in the classification.
- **The "no excess in EAS" is an average** of two different situations: in recessive genes the adjustment overshoots, and in dominant genes it leaves almost all of the excess.

**A compatible interpretation, not a demonstrated one.** The data fit with evidence for benignity that grows with the number of observations accumulating faster in NFE. That evidence includes the healthy homozygotes of criterion BS2 [1] and, more generally, any observation of the variant in healthy people. This is consistent with previous work. Dawood et al., reclassifying VUS in three genes with functional data, report that allele frequency criteria were essential for a much smaller share of the VUS from individuals of non-European ancestry (7.0% versus 21.6%) [11]. Chen et al. note that population data contribute more to downgrading VUS than to upgrading them [10].

## 4. What remains unexplained

**A small remainder.** With the contemporaneous counts, an excess of 1.1–1.3 remains in AFR and EAS, with an interval that excludes 1.

**The excess in dominant genes.** In dominant-only genes, the EAS excess is the largest of all (OR 3.33; 6.7 percentage points of VUS, on an NFE VUS rate of only 6.0%), and homozygotes do not explain it (2.83; 5.8 points). For these disorders, BS2 counts healthy heterozygotes, and their number goes with the number of observed alleles, which cannot be matched between groups. So we do not know whether it is the same pathway with a different count or something else.

**Variants absent from Europeans.** Each group was compared with itself, at equal frequency and homozygotes in the group itself. Variants not seen in NFE are VUS more often: AFR 1.18; EAS 1.53. So what matters is not only how much the variant has been observed in its own group, but also whether it has been seen in the European data.

**Two possible explanations, which these data do not separate:** that more evidence is available for variants seen in Europeans (more carriers in clinical cohorts, more literature), or that, given equal evidence, they are classified differently.

**What cannot be claimed.** The data do not show that laboratories treat variants differently according to the ancestry of their carriers. Nor can they rule it out, because the number of observations depends on ancestry.

## 5. The role of the global frequency

**The weight of each frequency.** In a model with laboratory, consequence and both frequencies, the weight of the maximum frequency is α = 0.85 [0.84–0.86]. The global frequency retains an effect of its own: at equal maximum frequency, a global frequency 10 times lower multiplies the odds of VUS by 1.35. Within each non-European group the effect is larger: ×1.9 in AFR.

**Contrast with the guidelines.** The recommendations call for using the frequency of the highest group, or its filtering allele frequency, not the global frequency [3–5]. In the literature we reviewed, we found no study that estimates the weight of each frequency in real classifications.

**Two possible readings.** Some laboratories may use the global frequency, which would be a departure from the guidelines. Alternatively, the global frequency may measure how often the variant has been observed: the same signal as the number of alleles or homozygotes, which fits with section 3. These data do not allow us to choose between the two.

**A suggestive coincidence.** The two laboratories that follow the maximum frequency almost exclusively (α of 0.96 and 0.92) are the two without an excess in AFR. But there are only 7 laboratories: this is not proof.

## 6. When the excess appears

**From the first submission.** The excess is already present in the first submission of each variant (AFR 1.31; EAS 1.52). It is larger when that laboratory classified the variant without being able to see other submissions (1.56 and 1.81). The excess therefore does not arise from laboratories repeating what they see in ClinVar. This does not change the fact that later submissions repeat the class of the first in 75–80% of cases.

**By year of entry into ClinVar.** The excess is concentrated in variants that entered up to 2021, and it persists in them today: submissions created from 2024 onward for these variants show it to the same degree (AFR 1.50; EAS 1.82). From 2022 onward, in AFR, the first-submission OR is 0.90 for variants from 2022–2023 and 0.88 for those from 2024 onward. In EAS, the first submission still shows an excess for variants from 2022–2023 (1.37); from 2024 onward it is 0.97, with a wide interval.

**It would be tempting to read this as a solved problem. The data do not allow it.** There are few recent European variants: from 2024 onward, 2,462 NFE-max variants entered ClinVar, compared with 14,196 AFR-max variants. Recent variants almost always have a single submission, so "entered recently" and "has a single submission" cannot be separated. And ClinVar gives the current class of each submission, not the class it had on entry.

**What can be said.** The excess lies in a specific, already existing set of variants: those that entered ClinVar up to 2021. In them it has not disappeared. In AFR, moreover, it appears only in variants with several submissions.

**Relation to the literature on discordance.** That literature associates more discordance with older classifications [25]. Here the pattern is not one of evaluation age: recent evaluations of older variants maintain the excess.

## 7. Differences between laboratories

**The excess is not uniform.** Among the 20 laboratories with the most submissions in the band, the AFR OR ranges from 0.71 to 2.33. The largest submitter (Labcorp/Invitae, 1.05) and PreventionGenetics (0.98) show no excess in AFR. Five laboratories, among them Blueprint, GeneDx, CeGaT and Mayo, have an OR of 2 or more. In EAS the pattern is more homogeneous: the OR is above 1 in all 20.

**Fit with the literature.** Discordance between laboratories is well documented [25–28]. These data add that, within a fixed frequency band, the difference between ancestry groups also varies from one laboratory to another.

**Caution about causes.** The differences may reflect how each laboratory weighs frequency and counts, which genes and what type of testing each one handles, and whether it shares data from its own patients. This analysis does not distinguish between them.

## 8. Relation to previous work

**Patient-level studies.** The studies that find more VUS in non-European patients [8–11] do not condition on frequency or on laboratory. This work shows that, at the variant level and with both conditions, a difference in the same direction remains in AFR and EAS, and that most of it goes together with the number of observations.

**A specific case: Chen et al.** Their data come from a single laboratory, Invitae [10]. They studied 1,689,845 patients tested with panels between 2014 and 2022, with the race, ethnicity or ancestry group indicated by the clinician, and found that patients who are not White European have more VUS per gene sequenced. The same laboratory appears in ClinVar today as Labcorp Genetics (formerly Invitae), with the same organization identifier, and it is the largest submitter in the band. At equal frequency it shows no excess in AFR (OR 1.05 [0.94–1.17]); in EAS it does (1.51 [1.34–1.68]). This suggests that, at least in AFR, the higher proportion of VUS per patient at that laboratory need not come from how it classifies variants at equal frequency. It could come from which variants each patient carries and how many times those variants have been observed in reference populations. This is not proof, for three reasons. Chen et al. count patients and VUS of any frequency, whereas we count submissions with a maximum frequency of 0.1–1%. Their groups are those indicated by the clinician; ours are the gnomAD group in which the variant is most frequent. And Chen et al. record the class reported to each patient between 2014 and 2022, whereas ClinVar gives the current class, and this laboratory's submissions in the band were last evaluated, at the median, in 2025.

**Variant-level studies.** Their results do not contradict ours. Dario compares, in 16 monogenic diabetes genes, variants seen only in Europeans with variants seen only in other groups [14]. The study finds slightly more VUS among the non-European variants (52.1% versus 45.8%), but concludes that the inequality its data support lies in the proportion of pathogenic variants, not in the raw VUS rate. Its design is different: variants exclusive to one group rather than a fixed frequency band, no conditioning on frequency or laboratory, and few genes. The design changes the result: the preprint version of that work counted each variant in every group in which it appears, and found no significant difference in VUS between AFR and NFE. The same happens in our data: within laboratory and without conditioning on frequency, there is no excess in AFR (OR 0.99), whereas per variant and without adjustment there is one (31.2% VUS versus 22.3%).

Sharo et al. find that variants common in Europeans and South Asians were more often reclassified toward lower confidence [13]. That is a different question: change of class, not the proportion of VUS at equal frequency. They attribute it, as a possibility, to these variants receiving classifications from more laboratories. In our data, NFE-max variants also have more submissions: 4.2 VUS or B/LB submissions on average, compared with 2.5–2.8 in the other groups.

## 9. Implications

With the caveats above:

**For those studying disparities in ClinVar.** The reference group should be defined with all gnomAD groups, not only with the continental ones or with `grpmax`. The comparison should be made at equal frequency and within laboratory. And it should be checked how much of the result depends on each of these adjustments (in AFR, the excess appears only when frequency is matched).

**For variant curation.** The excess is concentrated in an identifiable set: variants with a maximum frequency of 0.1–1% in AFR or EAS that entered ClinVar up to 2021. The data are compatible with re-evaluation of these variants with current gnomAD counts reducing part of the excess; they do not demonstrate it. If each group had the NFE VUS rate in the same stratum, there would be about 7,690 fewer VUS submissions [6,367 to 9,073], 4,516 of them in AFR and 2,588 in EAS. This figure does not mean that those classifications are wrong, only how many would not have occurred at the NFE rate.

**For patients.** We considered the alleles that a person carries at already classified variants (VUS or B/LB) with a frequency of 0.1–1% in their own group. Of these, 5.5% are VUS in NFE, 16.3% in AFR and 20.0% in EAS. This is an expected value under Hardy-Weinberg equilibrium, not a count in real people. It does not estimate the excess: it includes variants more frequent in FIN, ASJ or MID, so it does not measure the excess described in section 1. And gnomAD groups are groups of genetic similarity, not race or ethnicity categories declared by people.

**For reference resources.** If the difference depends on how many times each variant has been observed, increasing the sample size of non-European groups should speed up the accumulation of evidence. This analysis does not test that.

## 10. Limitations

**Which evidence each laboratory used.** We do not know which criteria each laboratory applied in each submission. gnomAD counts work as indicators of how much a variant has been observed, not as the evidence the laboratory had in front of it.

**History of each classification.** ClinVar gives the current class of each submission, not its history, and we did not use the monthly files that would allow it to be reconstructed. The last evaluation may postdate a reclassification.

**What cannot be matched between groups.** The number of alleles and the sample size of each group do not overlap. Comparisons at equal counts are limited to homozygotes and to the part of the data with a match (41.5–73.2% of submissions, depending on the group, in exact matching).

**Reference groups.** NFE is heterogeneous: a variant may be more frequent in a European subpopulation that gnomAD does not break down, so the problem we corrected with FIN and ASJ may persist on a smaller scale. gnomAD groups are broad groupings of genetic similarity and do not capture the local ancestry of admixed populations [15].

**Scope.** The analysis uses a single ClinVar release (November 2026), SNVs on the 22 autosomes and gnomAD v4.1 exome frequencies, and it compares only VUS with benign classifications: pathogenic classifications are not included.

**Laboratory names.** They are used as they appear in ClinVar, without merging affiliates.

**Variant-level measure.** It excludes variants with conflicting classifications, which are more common in NFE. For this reason the main measure is per submission.

**Verification.** The figures were recalculated with independent code, and the data were checked against the gnomAD and NCBI APIs. The original ClinVar submissions file was not re-read in full, and the work has not been reviewed by a specialist in clinical genetics.

## 11. Conclusion

**A modest, localized excess.** In ClinVar, low-frequency variants (0.1–1%) that are most common in African or East Asian groups are classified as VUS more often than equivalent NFE-max variants, in the same laboratory and at equal frequency. The excess is modest (OR 1.5–1.7), is present from the first submission and is concentrated in variants that entered ClinVar up to 2021.

**What explains it.** Most of it goes together with the difference in how many times each variant has been observed, which in turn reflects the unequal size of the reference populations. In recessive genes it disappears when observed homozygotes are matched. In dominant genes an excess remains that does not disappear with them, larger in EAS. Overall, a small remainder is unexplained.

**A methodological warning.** Defining the reference group from continental populations only, or with gnomAD's `grpmax`, inflates the difference. Under the continental definition, between a third and two thirds of the effect, on the log scale, was due to the poorly defined reference.
