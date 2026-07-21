# TCGA-PRAD RNA-seq ML Classifier

Bulk RNA-seq analysis of the TCGA-PRAD (prostate adenocarcinoma) cohort — from
raw data acquisition through exploratory analysis and machine learning, built
as a hands-on project to learn applied ML on real transcriptomic data.

**Cohort:** 554 samples from the GDC TCGA-PRAD project (STAR-Counts workflow) —
501 Primary Tumor, 52 Solid Tissue Normal (including matched pairs from the same
patient), plus one metastatic/recurrent outlier. See [`howto.md`](howto.md) for
environment setup and reproduction steps.

## Project structure
config/ # project config (paths, TCGA project ID)
data/
raw/ # gitignored — raw downloaded TSVs
processed/ # gitignored — assembled expression matrices
metadata/ # tracked — sample metadata, gene annotation
notebooks/ # numbered pipeline notebooks (this README walks through them)
figures/ # tracked — output plots, referenced below
results/ # tracked — small summary tables

## Pipeline

### 01 — GDC Query, Metadata Extraction, and Data Download
[`notebooks/01_gdc_query_and_download.ipynb`](notebooks/01_gdc_query_and_download.ipynb)

Queries the GDC API for the full TCGA-PRAD RNA-seq cohort (STAR-Counts
workflow), with no `sample_type` filter — so the pull includes both tumor and
normal tissue, including matched pairs from the same patient. Case-level and
sample-level metadata (Gleason score, sample type, diagnosis) is extracted
directly from the query response, downloaded per-file, and renamed from GDC's
internal file ID to a human-readable, sample-level TCGA barcode
(e.g. `TCGA-XX-XXXX-01A` for tumor vs. `-11A` for normal — this distinction
matters, since the patient-level barcode alone is *not* unique when a patient
has multiple samples).

A reusable ENSG → gene symbol annotation table is also built here
(`data/metadata/gene_annotation.csv`), extracted directly from the STAR-counts
files rather than pulled from an external source — this is what later
notebooks use to make gene lists human-readable.

**Cohort composition:**

![Cohort metadata summary](figures/cohort_metadata_summary.png)

*Sample type, Gleason score, and primary diagnosis distributions across all
554 samples.*

---

### 02 — Build TPM Expression Matrix
[`notebooks/02_build_expression_matrix_tpm.ipynb`](notebooks/02_build_expression_matrix_tpm.ipynb)

Reads TPM-normalized expression (`tpm_unstranded`) from each downloaded TSV,
assembles it into a single samples × genes matrix, and merges it with sample
metadata to build the ML-ready table. Adds the binarized classification label:
**Gleason score ≥8 → 1 (high), <8 → 0 (low)**.

Outputs (both gitignored under `data/processed/*`, since they're large and
fully regenerable from raw data): `expr_matrix_TPM.csv`, `df_ml1.csv`.

---

### 03 — QC and PCA
[`notebooks/03_qc_and_pca.ipynb`](notebooks/03_qc_and_pca.ipynb)

Checks whether the dominant axes of expression variance track real biology
(Gleason label, sample type) or technical artifacts (sequencing depth,
mitochondrial content, file size). Uses raw counts (not TPM) for the
sequencing-depth proxy, and filters mitochondrial genes by gene *name*
(`MT-` prefix) rather than gene *type*, since GENCODE's biotype field doesn't
encode chromosome location.

![PCA QC](figures/pca_qc_fixed.png)

*PC1/PC2 of log-transformed TPM expression, colored by label, Gleason score,
sample type, file size, sequencing depth, and %mitochondrial content.*

---

### 04 — ML Baseline: Logistic Regression on Gleason Label
[`notebooks/04_ml_baseline_logreg.ipynb`](notebooks/04_ml_baseline_logreg.ipynb)

Binary classifier (Gleason ≥8 vs. <8) trained on Primary Tumor samples only.
Top-variance gene selection (5000 genes) is computed on the training split
only, to avoid leaking test-set information into feature selection. L2-regularized
logistic regression, single 80/20 stratified train/test split.

![ROC curve](figures/roc_curve_logreg_baseline.png)

![Top predictive genes](figures/ml_logreg_top_genes.png)

*Top genes by model coefficient, mapped from Ensembl ID to gene symbol.
Full ranked coefficient table saved to `results/gleason_logreg_coefficients.csv`
for downstream pathway enrichment (notebook 07).*

---

### 05 — Differential Expression: Tumor vs. Normal
*Planned.* Matched-pair-aware DE analysis (DESeq2), validated against known
prostate cancer markers (KLK3/PSA, AMACR, ERG, PCA3).

### 06 — Unsupervised Subtype Clustering
*Planned.* Tumor-only clustering, checked against Gleason grade and
ETS-fusion-associated TF expression (ERG/ETV1/ETV4/FLI1) as a subtype proxy.

### 07 — Pathway Enrichment (GSEA)
*Planned.* GSEA/ORA on the Gleason classifier and DE gene lists against
MSigDB Hallmark gene sets.

### 08 — PPI Network and TF Activity
*Planned.* STRING PPI network on top Gleason-associated genes; per-sample
transcription factor activity inference (CollecTRI) by Gleason group.

---

## Known issues / fixes along the way

Documenting these here since they were real bugs worth remembering, not just
implementation details:

- **Sample ID collision (fixed):** an earlier version of notebook 01 used the
  patient-level `submitter_id` as the file-naming key, which is not unique
  for patients with both tumor and normal samples — this silently overwrote
  ~55 patients' files during renaming. Fixed by querying and using the
  sample-level barcode (`cases.samples.submitter_id`) instead.
- **Feature-selection leakage (fixed):** an earlier version computed top-variance
  gene selection on the full dataset before the train/test split, letting test-set
  variance influence which features the model could use. Fixed by computing
  variance on the training split only.
- **Mitochondrial gene filter (fixed):** an earlier QC pass filtered for
  mitochondrial genes using `gene_type.str.contains("Mt")`, which returns
  nothing — GENCODE's biotype field doesn't encode chromosome location.
  Fixed by filtering `gene_name` for the standard `MT-` prefix instead.