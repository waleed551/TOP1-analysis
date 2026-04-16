# TOP1 Cell-Type-Specific Expression Analysis in Alzheimer’s Disease

This repository contains R scripts for analyzing **TOP1 gene expression in Alzheimer’s Disease (AD) vs Control human single-nucleus RNA-seq data**, including:

- Seurat preprocessing and QC
- Clustering and cell-type annotation
- UMAP visualization
- TOP1 violin plots across conditions
- Cell-type-specific TOP1 analysis
- Pseudobulk TOP1 comparison by cell type
- Export of Seurat object to `.h5ad`

---

## System Requirements

### R Version
- R version 4.5.0 (2025-04-11)

### Platform
- Windows 11 x64

---

## Required Packages

### Core Analysis
- Seurat 5.4.0
- SeuratObject 5.3.0
- SeuratDisk 0.0.0.9021
- harmony 1.2.4

### Data Manipulation
- dplyr 1.1.4
- tidyr 1.3.1
- tibble 3.3.0
- purrr 1.1.0
- stringr 1.6.0
- readr 2.2.0

### Visualization
- ggplot2 4.0.2
- ggpubr 0.6.3
- ggrepel 0.9.8
- patchwork 1.3.2

### Other Dependencies
- future 1.70.0
- hdf5r 1.3.12
- reticulate 1.45.0
- Matrix 1.7-3

---

## Installation

Install CRAN packages:

```r
install.packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "tidyr",
  "tibble",
  "purrr",
  "stringr",
  "readr",
  "ggplot2",
  "ggpubr",
  "ggrepel",
  "patchwork",
  "future",
  "hdf5r",
  "reticulate",
  "Matrix"
))
