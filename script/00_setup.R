r
# ============================================================
# 00_setup.R
# Install all R packages needed for the TCGA-PRAD project.
# Run this once; it takes 15–30 minutes depending on internet.
# ============================================================

# --- Install BiocManager (the Bioconductor package installer) ---
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# --- Install Bioconductor packages ---
BiocManager::install(
  c("TCGAbiolinks",
    "DESeq2",
    "SummarizedExperiment",
    "EnhancedVolcano"),
  update = FALSE,
  ask = FALSE
)

# --- Install CRAN packages ---
install.packages(c("tidyverse", "pheatmap", "survival", "survminer"))

# --- Quick check that everything loads ---
library(TCGAbiolinks)
library(DESeq2)
library(EnhancedVolcano)
library(tidyverse)
library(pheatmap)
library(survival)
library(survminer)

cat("\nAll packages installed and loaded successfully.\n")