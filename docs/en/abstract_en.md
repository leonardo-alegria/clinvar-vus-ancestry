# Title and abstract

## Title

**More VUS at equal frequency: ClinVar classification of variants most common in African and East Asian populations.**

*Chosen on 18 December 2026 for medRxiv (the first of three options). The final title and the author block are in `title_page_en.md`. The two discarded options:*

- *The size of reference populations and the excess of variants of uncertain significance in ClinVar.*
- *Variants of uncertain significance in ClinVar by the gnomAD group in which the variant is most frequent: a submission-level, within-laboratory analysis.*

## Abstract

**Background.** Population frequency is the main evidence for benignity in germline variant classification, but gnomAD v4.1 includes about 556,000 non-Finnish Europeans (NFE) and only 17,000–43,000 individuals in each other continental group. Non-European patients receive more variants of uncertain significance (VUS), but previous studies do not compare variants at equal frequency or within laboratory.

**Methods.** We linked ClinVar (November 2026) to gnomAD v4.1 exomes (22 autosomes) and assigned each variant to its maximum-frequency group, excluding variants most frequent in Finnish, Ashkenazi Jewish or Middle Eastern individuals. Among 320,157 VUS or benign submissions from 542 laboratories for variants with a maximum frequency of 0.1–1%, we estimated Mantel-Haenszel odds ratios (OR) for VUS versus NFE within laboratory, at equal consequence and frequency sub-band.

**Results.** Variants most frequent in African (AFR) or East Asian (EAS) individuals were more often VUS: OR 1.47 (95% CI 1.38–1.57) and 1.67 (1.57–1.78). The excess was small or absent in South Asian and admixed American groups. Choosing the group among continental populations only raised the ORs to 1.95 and 2.12, because 41.3% of reference submissions concerned variants more frequent in those three populations. The excess was already present in the first submission and concentrated in variants entering ClinVar up to 2021. At equal frequency and observed homozygotes it disappeared in EAS (1.03) and remained at 1.04–1.21 in AFR. By mode of inheritance (GenCC), matching homozygotes removed it in recessive genes (AFR 0.95; EAS 0.67) but not in dominant genes (1.57; 2.83). For classifications predating gnomAD v4, the homozygotes then visible reduced it from 1.37 to 1.11–1.15 (AFR) and from 1.62 to 1.12–1.27 (EAS).

**Conclusions.** At equal frequency and within laboratory, variants most common in African or East Asian populations are more often VUS. Most of the excess tracks how often variants have been observed in gnomAD: in recessive genes it disappears when observed homozygotes are matched, as expected under the healthy-homozygote criterion (BS2), whereas in dominant genes an unexplained excess remains. Disparity studies should define the reference using all gnomAD populations.

## Short version, for limits of about 250 words

**Background.** Population frequency is the main evidence for benignity in variant classification, but gnomAD v4.1 includes about 556,000 non-Finnish Europeans (NFE) and only 17,000–43,000 individuals in each of the other continental groups. Previous studies of disparities in variants of uncertain significance (VUS) do not compare variants at equal frequency or within laboratory.

**Methods.** We linked ClinVar (November 2026) to gnomAD v4.1 exomes and assigned each variant to its maximum-frequency group, considering all 8 gnomAD groups. Among 320,157 VUS or benign submissions for variants with a maximum frequency of 0.1–1%, we estimated Mantel-Haenszel odds ratios (OR) for VUS versus NFE within laboratory, at equal consequence and frequency sub-band.

**Results.** Variants with their maximum frequency in African (AFR) or East Asian (EAS) individuals were more often VUS: OR 1.47 (95% CI 1.38–1.57) and 1.67 (1.57–1.78). Defining the group among continental populations only raised the ORs to 1.95 and 2.12. The excess was already present in the first submission and was concentrated in variants that entered ClinVar up to 2021. Matching observed homozygotes removed it in recessive genes (AFR 0.95; EAS 0.67), not in dominant genes (1.57; 2.83). With the homozygotes visible before gnomAD v4, it fell by between half and three quarters.

**Conclusions.** At equal frequency and within laboratory, variants most common in African or East Asian populations are more often classified as VUS. Most of the excess goes together with these variants having been observed fewer times in reference populations. Disparity studies should define the reference group using all gnomAD populations.

## Key points

- **Finding:** at equal frequency and in the same laboratory, variants most common in African or East Asian populations are classified as VUS more often than NFE-max variants (OR 1.5–1.7).
- **Method:** defining the reference group from continental populations only, or with gnomAD's `grpmax`, inflates this difference.
- **Mechanism and timing:** most of the excess goes together with how many times the variant has been observed in gnomAD. In recessive genes it disappears when observed homozygotes are matched; in dominant genes it does not. It is present from the first submission and is concentrated in variants that entered ClinVar up to 2021.
