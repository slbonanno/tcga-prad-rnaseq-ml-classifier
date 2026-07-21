# Prostate Cancer Transcriptomic Classifier (TCGA PRAD)

## Overview

This project builds a reproducible machine learning pipeline to analyze prostate cancer RNA-seq data from TCGA (PRAD cohort). The goal is to identify transcriptomic signatures associated with clinically relevant disease states (e.g., Gleason score categories).

This project is designed as a portfolio piece demonstrating:

* RNA-seq analysis
* machine learning on gene expression data
* reproducible bioinformatics workflows
* Git + Snakemake-based pipeline design

---

## Biological Question

Can gene expression profiles from prostate tumors predict clinically relevant disease severity?

We will focus on:

* TCGA PRAD RNA-seq dataset
* Clinical labels (Gleason score, tumor stage where available)

---

## Data Source

* TCGA Prostate Adenocarcinoma (PRAD)
* Expression: RNA-seq (counts / normalized matrices)
* Metadata: clinical annotations (Gleason score, survival, stage)

---

## Project Structure

```
prad-transcriptomic-classifier/
│
├── data/
│   ├── raw/            # downloaded TCGA data
│   ├── processed/      # cleaned expression matrices
│
├── notebooks/          # exploratory analysis
├── src/                # reusable Python code
├── workflow/           # Snakemake pipeline
├── results/            # outputs
├── figures/            # plots
├── reports/            # final report
├── logs/               # pipeline logs
│
├── environment.yml     # dependencies
├── README.md           # this file
```

---

## Key Concepts Used

### Markdown (.md)

Plain text files with formatting syntax used for documentation. Rendered automatically on GitHub.

### YAML (.yml / .yaml)

Human-readable structured data format used for environments, pipelines, and configuration files.

### Git

Version control system tracking changes in code and enabling reproducible development history.

---

## Initial Setup (completed)

```bash
mkdir prad-transcriptomic-classifier
cd prad-transcriptomic-classifier
git init
```

---

## Environment Setup

```bash
conda create -n prad_ml python=3.11
conda activate prad_ml

pip install numpy pandas scikit-learn matplotlib seaborn jupyter snakemake
```

Export environment:

```bash
conda env export > environment.yml
```

---

## Next Steps (in progress)

1. Download TCGA PRAD dataset
2. Build expression matrix
3. Define clinical label (Gleason classification)
4. Implement preprocessing pipeline
5. Train baseline ML model
6. Build Snakemake workflow
7. Generate reproducible report

---

## Design Philosophy

This project prioritizes:

* reproducibility over complexity
* interpretability over model novelty
* biological insight over algorithmic sophistication
* clean Git history over speed

---

## Author

Built as a computational biology portfolio project focused on translational cancer genomics and machine learning.

