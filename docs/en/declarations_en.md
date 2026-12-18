# Declarations

## Data availability

All data analysed in this study are publicly available.

- **ClinVar** (National Center for Biotechnology Information): release of 1 November 2026. The GRCh38 VCF (`clinvar_20261101.vcf.gz`) is available at https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/, and the monthly submissions file (`submission_summary_2026-11.txt.gz`) at https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/. Submission dates and the checks of the file reading were obtained from the NCBI E-utilities API (https://eutils.ncbi.nlm.nih.gov/entrez/eutils/), accessed on 2 December 2026.
- **gnomAD v4.1 exomes** (Broad Institute): sites VCF files, read by genomic range from https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/. The reading was checked against the gnomAD API (https://gnomad.broadinstitute.org/api) on 1 December 2026.
- **gnomAD v2.1.1 (exomes) and v3.1 (genomes):** allele counts, allele numbers (AN) and homozygote counts, retrieved from the MyVariant.info API (https://myvariant.info) and checked against the gnomAD API on 2 December 2026.
- **GenCC:** gene–disease assertions (`gencc-submissions.tsv`), downloaded from https://search.thegencc.org/download on 3 December 2026, with assertions up to 29 November 2026.

The aggregate results behind every table and figure (JSON and CSV files) are available with the code (see Code availability). No individual-level data were used.

## Code availability

The code for all analyses, figures and this manuscript is available at [TO ADD: GitHub repository URL]. The repository README explains how to obtain the data and reproduce the results. The code is released under the MIT License, and the aggregate results and figures under a Creative Commons Attribution 4.0 International (CC BY 4.0) licence.

## Ethics statement

This study used only publicly available, aggregate and de-identified data: variant classifications submitted to ClinVar, population allele counts from gnomAD and gene–disease assertions from GenCC. No participants were recruited and no individual-level data were accessed; ethical approval and informed consent were therefore not required.

## Funding

This work received no specific funding.

## Competing interests

The author declares no competing interests.

## Author contributions

Leonardo Alegría is the sole author and was responsible for all aspects of the work: conception and design of the study, data acquisition and analysis, interpretation of the results and writing of the manuscript.

## Use of artificial intelligence tools

The author used a generative artificial intelligence assistant ([TO ADD: name and version of the tool]) to write and review the analysis code, to support the statistical analysis, and to draft, edit and translate the text of this manuscript. The author reviewed and verified all code, analyses, results and text, and takes full responsibility for the content of this article.
