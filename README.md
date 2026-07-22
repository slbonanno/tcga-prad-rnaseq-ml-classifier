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