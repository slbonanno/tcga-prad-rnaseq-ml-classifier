# TCGA-PRAD RNA-seq ML Classifier

Bulk RNA-seq analysis of the TCGA-PRAD (prostate adenocarcinoma) cohort — from
raw data acquisition through exploratory analysis and machine learning, built
as a hands-on project to learn applied ML on real transcriptomic data.

**Cohort:** 554 samples from the GDC TCGA-PRAD project (STAR-Counts workflow) —
501 Primary Tumor, 52 Solid Tissue Normal (including matched pairs from the same
patient), plus one metastatic/recurrent outlier. See [`howto.md`](howto.md) for
environment setup and reproduction steps.

## Project structure

```
config/           # project config (paths, TCGA project ID)
data/
  raw/            # gitignored — raw downloaded TSVs
  processed/      # gitignored — assembled expression matrices
  metadata/       # tracked — sample metadata, gene annotation
notebooks/         # numbered pipeline notebooks (this README walks through them)
figures/           # tracked — output plots, organized by analysis
results/           # tracked — small summary tables
```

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

![Cohort metadata summary](figures/01_data_acquisition/cohort_metadata_summary.png)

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

![PCA QC](figures/03_qc/pca_qc_fixed.png)

*PC1/PC2 of log-transformed TPM expression, colored by label, Gleason score,
sample type, file size, sequencing depth, and %mitochondrial content.*

---

### 04 — ML Baseline: Logistic Regression on Gleason Label
[`notebooks/04_ml_baseline_logreg.ipynb`](notebooks/04_ml_baseline_logreg.ipynb)

Binary classifier (Gleason ≥8 vs. <8) trained on Primary Tumor samples only.
Top-variance gene selection (5000 genes) is computed on the training split
only, to avoid leaking test-set information into feature selection. L2-regularized
logistic regression, single 80/20 stratified train/test split.

![ROC curve](figures/04_ml_gleason/roc_curve_logreg_baseline.png)

![Top predictive genes](figures/04_ml_gleason/ml_logreg_top_genes.png)

*Top genes by model coefficient, mapped from Ensembl ID to gene symbol.
Full ranked coefficient table saved to `results/gleason_logreg_coefficients.csv`
for downstream pathway enrichment (notebook 07).*

---

### 05 — Differential Expression: Tumor vs. Normal
[`notebooks/05_de_tumor_vs_normal.ipynb`](notebooks/05_de_tumor_vs_normal.ipynb)

Paired DESeq2 design (53 matched tumor/normal patients, blocking on patient).
Validated against known prostate cancer markers before trusting anything
novel: AMACR, PCA3, ERG, and KLK3 all came back significant, correctly
directional, with effect sizes matching their known biology (PCA3's ~42-fold
tumor elevation vs. KLK3's more modest ~2-fold, consistent with KLK3/PSA
already being expressed in normal prostate epithelium).

![Volcano plot](figures/05_de_tumor_normal/de_volcano_tumor_vs_normal.png)
![DE heatmap](figures/05_de_tumor_normal/de_heatmap_top30_genes.png)
![Top DE genes vs. controls](figures/05_de_tumor_normal/de_top_genes_vs_controls_boxplot.png)

*Volcano plot, top-30-gene heatmap (samples cluster by tumor/normal without
being told to), and top DE genes vs. housekeeping controls (ACTB, GAPDH)
with Mann-Whitney significance brackets.*

---

### 06 — Unsupervised Subtype Clustering
[`notebooks/06_subtype_clustering.ipynb`](notebooks/06_subtype_clustering.ipynb)

K-means (k=2, tumor-only, top 2000 variable genes → 20 PCs) found structure
**independent of Gleason grade** (40% vs. 43% high-Gleason - no difference).
A literature-motivated ETS-fusion TF panel (ERG/ETV1/ETV4/FLI1) showed a
real but graded signal - confirmed via an unbiased genome-wide DE test
(ETV1 rank 227, FLI1 rank 631 of ~28k genes; ERG not significant despite
being the most-studied prostate fusion gene). A broader marker panel then
revealed the real driver: **immune infiltration (PTPRC, CD3D) and EMT/
stromal markers (SNAI2, VIM) showed the largest effect sizes in the whole
panel** - bigger than any ETS-TF gene - while proliferation and AR-pathway
markers were flat. This cluster split most likely reflects tumor
microenvironment composition, not a tumor-intrinsic molecular subtype - a
known confound in bulk RNA-seq clustering, documented here rather than
corrected for (true deconvolution tools like xCell/ESTIMATE are R-only,
noted as a future extension).

![Clusters vs Gleason](figures/06_clustering/clustering_pca_gleason.png)
![Immune/marker variance panel](figures/06_clustering/variance_check_immune_vs_housekeeping.png)

*Left: k-means clusters do not separate by Gleason grade. Right: immune
markers (PTPRC, CD3D, NKG7, MS4A1, etc.) show far more variance across
tumor samples than housekeeping or prostate-identity genes - illustrating
the microenvironment-composition confound directly.*

---

### 07 — Pathway Enrichment (GSEA / ORA)
[`notebooks/07_gsea_pathway_enrichment.ipynb`](notebooks/07_gsea_pathway_enrichment.ipynb)

Two analyses, both largely **weak/null after FDR correction** - an honest
negative result worth stating plainly rather than over-reading nominal
p-values. Pre-ranked GSEA on the Gleason classifier's gene coefficients
was underpowered by the 5000-gene pre-filter feeding it (GSEA needs the
full transcriptome to judge whether a gene set's members cluster unusually).
ORA on the tumor-vs-normal DE gene list was diluted because the significant
gene list (n=4559) was too large a fraction of the background (~23%) for
meaningful enrichment - only Myogenesis cleared correction.

![GSEA Hallmark top 10](figures/07_gsea/gsea_gleason_hallmark_top10.png)
![ORA Hallmark top 10](figures/07_gsea/ora_de_tumor_vs_normal_top10.png)

---

### 08 — Protein-Protein Interaction Network and TF Activity
[`notebooks/08_ppi_and_tf_activity.ipynb`](notebooks/08_ppi_and_tf_activity.ipynb)

Two independent analyses. **PPI** (STRING): networks for the top 40
Gleason-classifier genes and top 40 tumor-vs-normal DE genes, with STRING's
own background-corrected enrichment p-value (not just a raw edge/hub
count, which is biased toward well-studied genes). **TF activity**
(CollecTRI + decoupler, `dc.mt.ulm`): inferred per-sample TF activity,
compared Gleason high-vs-low and tumor-vs-normal separately - these produced
**completely different top hits** (zero overlap in the top 15), suggesting
the Gleason signature isn't just generic tumor biology riding along. A
three-way Venn (Gleason-significant TFs ∩ tumor-vs-normal-significant TFs ∩
curated immune-regulatory reference list) isolated **63 TFs specific to
Gleason severity** - notably including a cluster of developmental/homeobox
TFs (DLX1, HOXB6, MEOX1, MSX2, NKX6-1, TBXT, EOMES, GLI3...) not normally
active in adult prostate tissue, consistent with the known cancer-biology
pattern of aggressive tumors reactivating developmental gene programs, plus
MYCN, a documented driver of aggressive/treatment-resistant prostate cancer.

![PPI networks side by side](figures/08_ppi_tf/ppi_networks_side_by_side.png)
![TF Venn diagram](figures/08_ppi_tf/tf_venn_gleason_tumor_immune.png)

*This notebook's Gleason-specific TF signature is more biologically
coherent than notebook 07's pathway-level results - a genuine candidate
hypothesis (the developmental-TF-reactivation pattern) rather than a
diffuse signal.*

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
- **`de_results` index (recurring gotcha):** reloading DE results from CSV
  requires `pd.read_csv(..., index_col=0)` - without it, the gene-ID index
  gets replaced with plain row numbers and every downstream `.loc[]` lookup
  silently breaks. Hit repeatedly during notebook 05/06/08 development.
- **`figures/` reorg not yet reflected in notebook `savefig()` paths:**
  figures were manually reorganized into per-analysis subfolders after the
  fact; notebook code still writes to the old flat `figures/` path. Future
  reruns will need this updated, or will recreate flat files alongside the
  organized ones.
