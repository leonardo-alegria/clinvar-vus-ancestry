# More VUS at equal frequency: ClinVar classification of variants most common in African and East Asian populations

Code, aggregate results and manuscript sources for the preprint of the same title (Leonardo Alegría, medRxiv; the link will be added once the preprint is posted).

The study links ClinVar (November 2026 release) to gnomAD v4.1 exomes, assigns each variant to the gnomAD genetic ancestry group in which it is most frequent, and compares how often submissions are variants of uncertain significance (VUS) rather than benign or likely benign, at equal frequency and within laboratory (Mantel-Haenszel odds ratios with a gene-level bootstrap).

## Repository layout

| Path | Contents |
|---|---|
| `src/genoma_*.py` | Main analysis pipeline (variant list, gnomAD frequencies, linkage, main and secondary analyses) |
| `src/exp2_*.py` | Helper modules imported by the pipeline (Mantel-Haenszel within laboratory, frequency models, submission parsing) |
| `src/figuras_preprint.py` | Figures; it only reads `results/` |
| `verificacion/` | Independent re-implementations and checks against the official gnomAD and NCBI APIs (`v1`–`v9`, `v11`) |
| `results/` | Aggregate results behind every table and figure (JSON, CSV), stored without rounding where noted; `results/precision_completa/` holds unrounded re-runs used by the figures |
| `figuras/en/` | Figures of the manuscript (PNG, PDF and the CSV of plotted values) |
| `docs/en/` | Manuscript sources in Markdown and the scripts that assemble them and print the PDF |

File names, comments and docstrings in the code are in Spanish; the manuscript and this README are in English.

## Requirements

- Python 3.10 and the packages in `requirements.txt` (`pip install -r requirements.txt`).
- Internet access: gnomAD is read by HTTP range requests, and some checks query public APIs.
- Disk: about 1 GB for the ClinVar and GenCC downloads plus the intermediate caches. The gnomAD v4.1 exome VCFs (about 192 GB) are streamed, never written to disk.
- Memory: some steps load about 3 GB.
- To build the PDF only: Microsoft Edge, used by Playwright (`docs/en/generar_pdf.py`).

## Data

All input data are public. None are redistributed here; download them into `cache/` with these names:

| Data | Where to get it | Local path |
|---|---|---|
| ClinVar GRCh38 VCF, release of 1 November 2026 | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261101.vcf.gz | `cache/clinvar/clinvar_20261101.vcf.gz` |
| ClinVar submissions, November 2026 | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/ (`submission_summary_2026-11.txt.gz`) | `cache/clinvar/submission_summary_2026-11.txt.gz` |
| gnomAD v4.1 exomes (sites VCF) | https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/ | read remotely by `src/genoma_gnomad.py` |
| gnomAD v2.1.1 exomes and v3.1 genomes (counts) | MyVariant.info API (https://myvariant.info) | read by `verificacion/v8_gnomad_v2_lectura.py` |
| GenCC gene–disease assertions | https://search.thegencc.org/download (`gencc-submissions.tsv`; the preprint used the file downloaded on 3 December 2026) | `cache/gencc/gencc-submissions.tsv` |

Intermediate files are written to `cache/genoma/`. If you keep them elsewhere (for example on an external drive), set the environment variable `ANCESTRIA_CACHE_GENOMA` to that folder before running the scripts in `verificacion/` and `src/genoma_fin_asj_mid.py`.

## Reproducing the results

Scripts in `src/` are run as modules from the repository root, in this order:

1. `python -m src.genoma_variantes` — single-nucleotide variants from the ClinVar VCF.
2. `python -m src.genoma_gnomad todos`, then again with the environment variable `GENOMA_CAMPOS=nhom` (observed homozygotes). Network-bound; it can be interrupted and resumed.
3. `python -m src.genoma_analisis max8` — linkage, submissions by laboratory and main analysis (outputs with the suffix `_max8`; without `max8`, the previous group definition).
4. `python -m src.genoma_controles`, `src.genoma_definiciones`, `src.genoma_mecanismo`, `src.genoma_homocigotos`, `src.genoma_tablas`, `src.genoma_modelo_aditivo` (twice: without arguments and with `estandarizado`), `src.genoma_fin_asj_mid` and `src.genoma_herencia`.
5. The verification scripts, run as `python verificacion/<name>.py`, from `v1` to `v9`. The `_lectura` scripts download the data used by `v8` and `v9` (gnomAD v2/v3 counts and ClinVar submission dates); `v8_gnomad_v2_validacion.py` checks those counts against the gnomAD API. Then `v11_precision_completa.py` repeats `v5`, `v6`, `v8` and `v9` without rounding (one at a time, then `comparar`).
6. `python src/figuras_preprint.py --idioma en` — figures in `figuras/en/`.
7. `python docs/en/ensamblar_manuscrito.py` and `python docs/en/generar_pdf.py` — the manuscript in Markdown and PDF.

Every random step uses a fixed seed, stored in its results file. Each script describes its inputs and outputs in its docstring.

## License

- **Code** (`src/`, `verificacion/` and the scripts in `docs/en/`): MIT License, see `LICENSE`.
- **Aggregate results** (`results/`) **and figures** (`figuras/en/`): Creative Commons Attribution 4.0 International (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). You may reuse them with attribution to the preprint.

The input data (ClinVar, gnomAD, GenCC) are not part of this repository and keep their own terms of use.

## Citation

If you use this code or these results, please cite the preprint (reference to be added once it is posted).
