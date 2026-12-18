# Methods

## 1. Data

### 1.1 ClinVar

- **Variants:** ClinVar VCF [2] for GRCh38, release of 1 November 2026 (`clinvar_20261101.vcf.gz`). We kept single-nucleotide variants (`CLNVC = single_nucleotide_variant`, with one-base reference and alternate alleles) on the 22 autosomes: 4,098,952 SNVs.
- **Aggregate classification** of each variant: field `CLNSIG`. It is used only in the variant-level analysis (section 4.1).
- **Gene:** first gene in the `GENEINFO` field.
- **Consequence:** the most severe of those annotated in the `MC` field, in this order:
  1. loss of function (`nonsense`, `stop_lost`, `initiator_codon_variant`, `frameshift_variant`);
  2. splice site (`splice_donor_variant`, `splice_acceptor_variant`);
  3. missense;
  4. synonymous;
  5. UTR (5′ or 3′);
  6. intron;
  7. other.
- **Submissions:** file `submission_summary_2026-11.txt.gz` from the same release, with one record per submission (SCV), joined to the variants by `VariationID`. Four fields of each submission are used:
  - **Laboratory:** field `Submitter`, with whitespace normalized and without merging affiliated submitters.
  - **Classification,** grouped into four categories:
    - VUS: *uncertain significance*, including the high, medium and low VUS subcategories;
    - B/LB: *benign*, *likely benign* and *benign/likely benign*;
    - P/LP: *pathogenic* and *likely pathogenic*, including low-penetrance classes;
    - other: everything else.
  - **Year of last evaluation:** field `DateLastEvaluated`.
  - **Collection method:** field `CollectionMethod`.

### 1.2 gnomAD

- **Version:** gnomAD v4.1 [7], exomes, 22 autosomes. Records with a PASS filter were read by genomic range, without downloading the full files.
- **Fields:** for each of the 8 genetic ancestry groups (AFR, AMR, ASJ, EAS, FIN, MID, NFE and SAS), the alternate allele count (AC), the number of called alleles (AN) and the allele frequency (AF). Overall: global AF, AC and AN; number of observed homozygotes (`nhomalt`); gnomAD's maximum-frequency group (`grpmax`) and its AF; and the maximum filtering allele frequency (FAF95).
- **Sample size** differs greatly between groups: about 556,000 NFE individuals, 43,000 SAS, 22,000 AMR, 20,000 EAS and 17,000 AFR. In the band analyzed, the AN of NFE is 1.07–1.11 million and that of the other groups 31,000–86,000.

### 1.3 Linkage and filters

- **Linkage:** by chromosome, position, reference allele and alternate allele. The ClinVar reference allele matches gnomAD's at 100% of shared positions on the 22 chromosomes.
- **With a PASS record in gnomAD:** 2,743,531 ClinVar SNVs.
- **Coverage:** we required AN ≥500,000 in NFE and AN ≥20,000 in AMR, leaving 2,579,524 variants in 17,556 genes.
- **After the corrected group definition (section 2.1):** 2,298,022 variants. Their submissions with a maximum AF between 0.005% and 5% number 1,750,190, from 1,498 laboratories.

## 2. Definitions

### 2.1 Maximum-frequency group

- **Group of each variant:** the group, among NFE, AMR, AFR, EAS and SAS, in which its AF is highest. NFE is the reference group. We call a variant "AFR-max" (or NFE-max, and so on) when its maximum AF is in that group.
- **Corrected definition (main):** in addition, the variant's AF in FIN, ASJ and MID may not exceed that maximum AF. In other words, the maximum frequency across the 8 groups must lie in one of the five groups compared.
- **Why it was corrected:** with the previous definition, 41.3% of the band submissions assigned to NFE concerned variants even more frequent in FIN, ASJ or MID.
- **Check:** those submissions were compared with the rest of NFE by Mantel-Haenszel within laboratory × consequence × sub-band, with 95% CIs from the gene-level bootstrap. The sub-band was taken in two ways: from the NFE AF and from the true maximum AF across the 8 groups. Each comparison was repeated also matching observed homozygotes (0, 1–2, 3–9, ≥10).

Code: `src/genoma_fin_asj_mid.py`.

### 2.2 Frequency band and sub-bands

- **Main band:** maximum AF of 0.1–1% (≥0.001 and <0.01).
- **Sub-bands:** quarter-decades of log10 of the maximum AF: 0.100–0.178%, 0.178–0.316%, 0.316–0.562% and 0.562–1%.
- **Secondary band:** maximum AF of 0.01–0.1%.

### 2.3 Unit of analysis and outcome

- **Unit:** the submission (variant × laboratory) classified as VUS or as B/LB. P/LP submissions and those of other classes are not included.
- **Outcome:** the submission being VUS.
- **Main band:** 320,157 submissions on 111,693 variants from 542 laboratories.

| Group | NFE | AFR | EAS | SAS | AMR |
|---|---:|---:|---:|---:|---:|
| Submissions | 58,661 | 131,928 | 51,498 | 54,042 | 24,028 |

## 3. Main analysis: within-laboratory OR

- **Comparison:** each group (AMR, AFR, EAS or SAS) against NFE, separately.
- **Estimator:** Mantel-Haenszel odds ratio for VUS versus B/LB [16].
- **Strata:** laboratory × consequence × maximum-AF sub-band. Each laboratory is a stratum of its own. Only strata with submissions from both groups and both classes contribute.
- **Confidence interval:** 95% CI from the percentiles of a bootstrap that resamples whole genes with replacement (1,000 replicates, seed 2026). This accounts for variants in the same gene not being independent.
- **Code:** `src/genoma_analisis.py` (`max8`) and `src/exp2_envios_analisis.py`.

**Additional stratifications**, with the same estimator:

- consequence × sub-band only;
- adding the 5-year period of last evaluation;
- clinical testing submissions only (`CollectionMethod = clinical testing`);
- variants with a single submission and variants with two or more, separately.

**By laboratory:** OR stratified by consequence × sub-band within each of the 20 laboratories with at least 2,000 submissions in the band.

## 4. Secondary analyses

### 4.1 Variant level

- **Measure:** for each group, the proportion of variants whose aggregate classification is VUS among those that are VUS or B/LB. Variants with conflicting classifications are not included in this measure.
- **Comparisons:** difference from NFE, with a 95% CI from the gene-level bootstrap; Cochran-Mantel-Haenszel OR stratified by gene; and OR stratified by consequence × sub-band.
- **Multiple-testing correction:** Benjamini-Hochberg [17].

### 4.2 Sensitivity to the definition of the group and of the frequency

The OR of section 3 was repeated with six definitions (500 bootstrap replicates; `src/genoma_definiciones.py`):

1. maximum across 5 groups (the previous definition);
2. gnomAD's `grpmax`;
3. maximum across the 8 groups (the main definition);
4. gnomAD's maximum FAF95;
5. maximum FAF95 and maximum across the 8 groups;
6. strict: the main definition plus AF <0.1% in FIN, ASJ and MID.

FAF95 is used as a conservative sensitivity analysis [4], not as a correction for sampling noise (section 5.4).

### 4.3 Controls

With 500 replicates (`src/genoma_controles.py`), we added to the strata, separately: the gene; the number of submissions for the variant; and the gene and the number of submissions together. We also restricted the analysis to genes with at least 10 pathogenic SNVs in ClinVar and, separately, to the remaining genes; and to variants without expert panel review.

The number of submissions depends partly on the classification itself, so adjusting for it conditions on something downstream of the outcome. It is presented as a control, not as a main estimate.

**Model with gene as a fixed effect.** With gene inside the strata, only 6–8% of submissions fall in strata containing both groups. We therefore also fitted a submission-level logistic regression, each group versus NFE separately:

`logit P(VUS) = group + stratum + gene`

- **Stratum:** the strata of each Mantel-Haenszel specification, as a single fixed effect: laboratory × consequence × sub-band and, in other specifications, also × observed homozygotes (section 4.5) or × number of submissions.
- **Submissions used:** genes and strata whose submissions are all VUS or all B/LB are removed iteratively, because they carry no information on the group effect.
- **Confidence interval:** robust standard errors clustered by gene. They were checked against the gene-level bootstrap (200 replicates) and, without gene, against Mantel-Haenszel.
- **Comparison between models:** the OR is non-collapsible, so each fit was also translated into percentage points of "excess" VUS: the observed VUS percentage among the group's submissions minus the percentage expected with the group coefficient set to zero.
- **Fitting:** Newton's method with sparse matrices and a penalty of 10⁻⁴ on the fixed effects, which pins down the non-identified directions. Multiplying it by 100 changes the OR by 0.01 at most.

Code: `src/genoma_modelo_aditivo.py`.

**Mode of inheritance of the gene.** The BS2 criterion uses healthy homozygotes when the disorder is recessive and heterozygotes when it is dominant [1]. To see whether homozygotes absorb the excess mainly in recessive genes, genes were split according to GenCC [18]:

- **Data:** the GenCC assertions export (`gencc-submissions.tsv`), downloaded on 3 December 2026, with assertions up to 29 November 2026.
- **Assertions used:** those classified as Definitive, Strong or Moderate. As a sensitivity analysis, Supportive ones as well.
- **Categories:** recessive only, dominant only, both (or semidominant), and no data. Each gene was looked up by its current HGNC symbol and, if not found, by the submitted symbol.
- **Comparison:** within each category, the main Mantel-Haenszel analysis, without and with observed homozygotes in the strata (section 4.5).
- **Confidence interval:** gene-level bootstrap with 200 replicates. In each replicate, genes are resampled once for all categories, which also gives CIs for the ratio "OR with homozygotes / OR without them" and for its comparison between recessive and dominant genes.

Code: `src/genoma_herencia.py`.

### 4.4 Magnitude

- **Excess VUS submissions:** the VUS submissions observed in each group minus those expected if, in each stratum (laboratory × consequence × sub-band), the group had the VUS rate of NFE.
- **Excluded strata:** those with fewer than 5 NFE submissions.
- **Confidence interval:** 95% CI from the gene-level bootstrap (500 replicates).
- **Expected per-person burden:** described separately, as the sum of 2 × the group's AF over the variants that ClinVar classifies as VUS. It is an expected value under Hardy-Weinberg equilibrium, not a count in people.

### 4.5 Absolute counts

Code: `src/genoma_mecanismo.py` and `src/genoma_homocigotos.py`.

- **Expected homozygotes:** sum over the 8 groups of (AN/2) × AF², under Hardy-Weinberg equilibrium.
- **Observed homozygotes:** `nhomalt` from gnomAD v4.1 exomes, in 4 bins (0, 1–2, 3–9 and ≥10) and, as a check, in 7.
- **Use:** each count was added to the strata of section 3.
- **Overlap:** for each specification we recorded what share of submissions falls in strata containing both groups. Specifications with little overlap are not interpreted as estimates of the effect.

### 4.6 Model with both frequencies

Code: `src/exp2_envios_frecuencia.py`.

- **Model:** submission-level logistic regression on the 1,113,146 VUS or B/LB submissions with a maximum AF of 0.01–1%:

  `logit P(VUS) = laboratory + consequence + b_max · log10(maximum AF) + b_glob · log10(global AF)`

- **Laboratories:** those with at least 300 submissions have their own effect; the rest are pooled.
- **Weight of the maximum AF:** α = b_max / (b_max + b_glob). It equals 1 if only the maximum AF matters and 0 if only the global AF matters.
- **Confidence interval:** 95% CI from the gene-level bootstrap, with 100 replicates for the full model and 40 for the other fits: with a group effect, by period, by group, by laboratory, and with gnomAD's frequencies (`grpmax`, FAF95).

## 5. Additional analyses

All four use the main band and the corrected definition. Their code is in `verificacion/` and shares nothing with `src/`. Mantel-Haenszel ORs have 95% CIs from the gene-level bootstrap with 200 replicates, and weighted ORs with 500.

### 5.1 Matching and weighting on frequency and homozygotes

Code: `verificacion/v6_emparejar.py`.

1. **Exact matching in fine cells.** The cells are laboratory × consequence × maximum AF in 16 bins per decade, in two versions: adding the exact class of observed homozygotes, in 12 classes (0, 1, 2, 3, 4, 5, 6–7, 8–10, 11–15, 16–25, 26–50 and ≥51); or adding the number of alleles in quarter-decades. The OR is a Mantel-Haenszel OR over the cells containing both groups. As an alternative we compute the OR of the matched rates, which compares each submission in the group with its NFE matches.
2. **Overlap weighting** [19]. The propensity score comes from a logistic regression of group on: laboratory and consequence; a cubic polynomial of log10 of the maximum AF, and the sub-band; and, depending on the specification, a cubic polynomial of log(1 + homozygotes) with indicators for 0, 1 and 2 homozygotes, and a cubic polynomial of log10 of the number of alleles. Only laboratories with at least 20 submissions from each group are included; they retain 96–99% of each group's submissions.
3. **Diagnostics.** For each specification we compute the standardized mean difference of each covariate, before and after (considered balanced below 0.1 in absolute value); the share of each group's submissions that have a match; and the effective sample size, (Σw)² / Σw².

### 5.2 Homozygotes from the gnomAD version of each period

Code: `verificacion/v8_gnomad_v2_lectura.py`, `v8_gnomad_v2_validacion.py` and `v8_gnomad_v2.py`.

- **Data:** counts from gnomAD v2.1.1 (exomes, 2018–2019) [20] and v3.1 (genomes, October 2020) [21]: alleles, AN and homozygotes, overall and by group.
- **Source:** queries to the MyVariant.info API with hg38 coordinates [22], for 484,276 variants.
- **Special cases:** ambiguous queries were excluded. A variant absent from a version counts as having 0 homozygotes.
- **Validation:** 200 random variants against the official gnomAD API, with 11,865 counts compared and zero differences.
- **Contemporaneous count:** that of v2.1.1, or the sum of the homozygotes in v2.1.1 (exomes) and v3.1 (genomes). It was added to the strata in the same 4 bins as the v4.1 count.
- **Periods of last evaluation:**

| Last evaluation | Contemporaneous count |
|---|---|
| Up to 2018 | v2.1.1 (the oldest version queried) |
| 2019–2020 | v2.1.1 |
| 2021–2023 | v2.1.1 + v3.1 |
| From 2024 | v4.1 |
| Pre-v4 block (up to 2023, 148,140 submissions) | each of the three counts |

- **Contemporaneous frequencies:** as a separate check, the group and the band were also defined with the v2.1.1 frequencies.

### 5.3 First submission of each variant

Code: `verificacion/v9_primer_envio_lectura.py` and `v9_primer_envio.py`.

- **Creation dates:** the submission files do not record when each submission was created. We read it from the full ClinVar record (NCBI E-utilities, `efetch`, VCV format, in batches of 50) for the 61,252 band variants with more than one submission: 285,046 submissions.
- **Cut-off:** submissions created after 1 November 2026, the date of the release used, were discarded.
- **Variants with a single submission:** the local table was used.
- **Check:** in 61,017 of the 61,033 comparable variants, the number of VUS or B/LB submissions matches the local table.
- **Definitions:**
  - **First submission:** the one with the earliest creation date. There are 110,485 variants; 1,354 first submissions that are neither VUS nor B/LB are left out.
  - **Classified "blind":** a first submission whose last evaluation predates the creation of the variant's second submission.
  - **Year of entry of the variant into ClinVar:** the year its first submission was created.
- **Analysis:** the OR of section 3 in five sets: the first submission of each variant; the first submissions of variants with several, split into "blind" and later re-evaluated; the submissions after the first; all of the above, by period of entry of the variant; and evaluations from 2024 onward, by period of entry.

### 5.4 Sampling noise in the maximum AF

Code: `verificacion/v7_ruido_af.py`.

- **The problem:** the maximum AF is the maximum of estimates whose precision differs greatly between groups, so in small groups it tends to be overestimated.
- **Simulation-extrapolation** [23]:
  - **Added noise:** binomial noise of known size is added to the counts, AC′ ~ Binomial(AN/λ, AC/AN), with the real AN of each variant and group, for λ = 0.5, 1, 1.5 and 2.
  - **Replicates:** 20 per value of λ (seed 20261203). In each, the maximum-AF group, the FIN, ASJ and MID exclusion, the band and the sub-band are recomputed. The OR is recalculated with the real classifications.
  - **Extrapolation:** the curve of the OR against λ is extrapolated to λ = −1, which corresponds to noise-free frequencies, with a quadratic fit and a linear fit.
  - **Scope:** 481,620 variants with an observed maximum AF of 0.02–5% (1,130,364 VUS or B/LB submissions), because noise can move them into or out of the band.
- **Simulated null hypothesis:**
  - **Simulated classifications:** they depend only on laboratory, consequence and maximum AF, through the same function for all groups, fitted to the data. The observed AFs are taken as true.
  - **Comparison:** the OR without noise against the OR after resampling the counts with the real ANs. The difference is the OR that noise creates on its own.

## 6. Independent verification

Code: `verificacion/v1`–`v5`.

| Check | Scope | Result |
|---|---|---|
| gnomAD frequencies against its official API | 400 random variants (seed 20261201); 10,800 counts of alleles, AN and homozygotes | Zero differences |
| ClinVar reading against the NCBI API | 150 random variants (seed 20261202) and their 474 submissions | Position, gene, aggregate classification, laboratory and classification of each submission identical |
| Recalculation of the main figures with independent code | 81 figures | 78 identical, 2 at the rounding boundary and 1 different by design |
| Analytic Mantel-Haenszel CIs | All stratifications in the recalculation | Robins-Breslow-Greenland [24], as a contrast to the gene-level bootstrap |

The only discrepancy with ClinVar is 12 unclassified submissions from a single submitter, which are not part of the analysis. The original submissions file was not re-read in full; it was checked by sampling and, for variants with several submissions, against the API (section 5.3).

## 7. Software and reproducibility

- **Software:** Python 3.10.9, with pandas 2.3.3, NumPy 1.26.4, SciPy 1.15.3, scikit-learn 1.7.2, PyArrow 25.0.1, requests 2.32.5 and Matplotlib 3.10.9 (figures).
- **Seeds:** every random analysis uses a fixed seed, stored in its results file.
- **Order of execution** (scripts in `src/` are run as modules, `python -m src.<name>`):
  1. `src/genoma_variantes.py`;
  2. `src/genoma_gnomad.py`, and again with `GENOMA_CAMPOS=nhom` for the observed homozygotes;
  3. `src/genoma_analisis.py max8`;
  4. `src/genoma_controles.py`, `src/genoma_definiciones.py`, `src/genoma_mecanismo.py`, `src/genoma_homocigotos.py`, `src/genoma_tablas.py`, `src/genoma_modelo_aditivo.py` (twice: without arguments and with `estandarizado`), `src/genoma_fin_asj_mid.py` and `src/genoma_herencia.py`;
  5. the scripts in `verificacion/`, from `v1` to `v9`, and `v11`, which repeats the calculations of `v5`, `v6`, `v8` and `v9` without rounding, for the figures;
  6. `python src/figuras_preprint.py`, which only reads `results/`.
- **Data:** all input data are public. ClinVar files are downloaded from the NCBI FTP site. gnomAD is read by range from its public files. The GenCC table is downloaded from its website (https://search.thegencc.org/download). Intermediate caches are not distributed; the scripts regenerate them.
