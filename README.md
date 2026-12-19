# RNA-seq Differential Expression Analysis — Airway Dataset

Differential gene expression analysis of human airway smooth muscle cells treated with dexamethasone, using DESeq2.

## Background

Dexamethasone is a glucocorticoid widely used to treat airway inflammation in asthma. Himes et al. (2014, *PLoS One*) profiled gene expression in primary human airway smooth muscle cells from four donors, comparing dexamethasone-treated and untreated samples by RNA-seq. This project re-analyses that dataset end-to-end in R to practice a standard differential-expression workflow.

## Dataset

- **Source:** `airway` Bioconductor package (built-in)
- **Samples:** 8 total — 4 cell lines, each with treated and untreated
- **Comparison:** dexamethasone-treated vs. untreated
- **Original study:** Himes BE et al. (2014). *RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid-responsive gene that modulates cytokine function in airway smooth muscle cells.* PLoS One 9(6): e99625.

## Methods

1. Loaded counts and sample metadata from the `airway` SummarizedExperiment.
2. Filtered out genes with total counts < 10 across all samples.
3. Built the DESeq2 design `~ cell + dex`, controlling for cell-line origin.
4. Fit the negative binomial GLM and ran the Wald test on the treatment term.
5. Visualized results with EnhancedVolcano and generated a heatmap of the top 30 differentially expressed genes on variance-stabilized counts.

## Results

| Output | File |
|--------|------|
| Full DE results table | `result/deseq2_results.csv` |
| Volcano plot | `figures/volcano_airway.png` |
| Heatmap of top 30 DE genes | `figures/heatmap_top30.png` |

Significance thresholds: adjusted p-value < 0.05 and |log2 fold change| > 1.

## Reproducibility

Required R packages (Bioconductor + CRAN):

- `airway`, `DESeq2`, `SummarizedExperiment`, `EnhancedVolcano`
- `tidyverse`, `pheatmap`, `survival`, `survminer`

Steps to reproduce:

1. Clone this repository.
2. Open the `.Rproj` file in RStudio.
3. Run `script/00_setup.R` once to install packages.
4. Run `script/01_deseq2_airway.R` to produce the results and figures.

## Author

**Muhammad Faizan** — MPhil Molecular Biology candidate, Center of Excellence in Molecular Biology (CEMB), University of the Punjab, Lahore, Pakistan.

Research interests: oncology, host–pathogen interactions, tumor microbiota, biomarker discovery.

GitHub: [@faizan-microbio](https://github.com/faizan-microbio)
