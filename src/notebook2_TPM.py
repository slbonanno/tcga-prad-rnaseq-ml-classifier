
# stuff

# %%

from pathlib import Path
import json
import pprint
import yaml
import pandas as pd

# where are we
import os
os.chdir("/Users/shivanbonanno/science/projects/prad-transcriptomic-classifier")
print(os.getcwd())


# %%

# ============================================================
# TCGA PRAD DATA ACQUISITION PIPELINE
# ============================================================
# Step 1: Query GDC API for RNA-seq files
# Step 2: Filter TCGA-PRAD cohort
# Step 3: Extract file metadata
# Step 4: Save manifest for downstream download
# ============================================================

import yaml
import requests
import json
from pathlib import Path

# ============================================================
# [1] LOAD CONFIG
# ============================================================
# Centralized settings (paths, cohort definitions, etc.)
# This ensures reproducibility across runs
# ============================================================

with open("config/config.yaml", "r") as f:
    config = yaml.safe_load(f)

PROJECT_ID = config["tcga"]["project_id"]

# Output location for manifest
RAW_DIR = Path(config["paths"]["data_raw"])
RAW_DIR.mkdir(parents=True, exist_ok=True)
MANIFEST_DIR = Path(config["paths"]["manifest"])
MANIFEST_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = MANIFEST_DIR / "tcga_prad_manifest.json"

# ============================================================
# [2] DEFINE GDC API QUERY
# ============================================================
# We query the GDC "files" endpoint, which returns metadata
# about downloadable sequencing files.
#
# We apply structured filters:
#   - project = TCGA-PRAD
#   - data type = gene expression quantification
#   - category = transcriptome profiling
# ============================================================

GDC_ENDPOINT = "https://api.gdc.cancer.gov/files"
import json

filters = {
    "op": "and",
    "content": [
        {
            "op": "=",
            "content": {
                "field": "cases.project.project_id",
                "value": ["TCGA-PRAD"]
            }
        },
        {
            "op": "=",
            "content": {
                "field": "data_category",
                "value": ["Transcriptome Profiling"]
            }
        },
        {
            "op": "=",
            "content": {
                "field": "data_type",
                "value": ["Gene Expression Quantification"]
            }
        },
        {
            "op": "=",
            "content": {
                "field": "analysis.workflow_type",
                "value": ["STAR - Counts"]
            }
        }
    ]
}

params = {
    "filters": json.dumps(filters),   # 🔥 THIS is the fix
    "fields": ",".join([
        "file_id",
        "file_name",
        "data_type",
        "data_format",
        "experimental_strategy",
        "analysis.workflow_type",
        "file_size",
        "md5sum",
        "cases.case_id",
        "cases.submitter_id",
        "cases.samples.sample_type",
        "cases.diagnoses.primary_diagnosis",
        "cases.diagnoses.gleason_score",
        "cases.diagnoses.vital_status"
    ]),
    "format": "JSON",
    "size": 1000
}


# %%

import requests
import json
import pandas as pd
import pprint

print("Querying GDC API for TCGA-PRAD files...")

response = requests.get(GDC_ENDPOINT, params=params)

if response.status_code != 200:
    raise Exception(f"GDC request failed: {response.status_code}")

data = response.json()

# Save FULL raw response (critical for debugging + reproducibility)
with open("data/raw/gdc_raw_response.json", "w") as f:
    json.dump(data, f, indent=2)

hits = data["data"]["hits"]

print(f"Retrieved {len(hits)} files")

# -----------------------------
# STEP: inspection layer (IMPORTANT)
# -----------------------------

print("\nTop-level keys in one hit:")
print(hits[0].keys())

print("\nPretty print one full hit:")
pprint.pp(hits[0])

# %%

# -----------------------------
# STEP: temporary "exploration table"
# -----------------------------

df_hits = pd.json_normalize(hits)

print("\nFlattened columns available from GDC response:")
print(df_hits.columns)

print(f"number of rows: {df_hits.shape[0]}")
df_hits.head()

print(f"ex of full cases entry: {df_hits['cases'].iloc[0]}")

# %%
###################################################
## inspect consistency of cases column

from collections import Counter

case_key_counts = Counter()

for x in df_hits["cases"]:
    if isinstance(x, list) and len(x) > 0:
        case_key_counts.update(x[0].keys())

print("Top-level keys in cases (frequency across rows):")
for k, v in case_key_counts.most_common():
    print(f"{k:30s} {v}")


# inspect how many instances of some key columns
import pandas as pd

def summarize_structure(x):
    if not isinstance(x, list) or len(x) == 0:
        return pd.Series({"has_case": False})
    
    case = x[0]
    return pd.Series({
        "has_case": True,
        "n_diagnoses": len(case.get("diagnoses", [])),
        "n_samples": len(case.get("samples", [])),
        "has_gleason": any("gleason_score" in d for d in case.get("diagnoses", [])),
        "sample_types": [s.get("sample_type") for s in case.get("samples", []) if isinstance(s, dict)]
    })

print(df_hits["cases"].apply(summarize_structure).head())

# %%
###################################################
## extract more columns
import pandas as pd

def extract_core_fields(case_list):
    if not isinstance(case_list, list) or len(case_list) == 0:
        return pd.Series({
            "case_id": None,
            "submitter_id": None,
            "gleason_score": None,
            "primary_diagnosis": None,
            "sample_type": None
        })

    case = case_list[0]

    case_id = case.get("case_id")
    submitter_id = case.get("submitter_id")

    # samples (first only)
    samples = case.get("samples", [])
    sample_type = samples[0].get("sample_type") if samples else None

    # diagnoses (may have multiple entries)
    gleason = None
    primary_dx = None

    for d in case.get("diagnoses", []):
        # capture first Gleason
        if gleason is None and "gleason_score" in d:
            gleason = d.get("gleason_score")

        # capture first primary diagnosis (even if repeated/multiple exist)
        if primary_dx is None and "primary_diagnosis" in d:
            primary_dx = d.get("primary_diagnosis")

        # stop early if both found
        if gleason is not None and primary_dx is not None:
            break

    return pd.Series({
        "case_id": case_id,
        "submitter_id": submitter_id,
        "gleason_score": gleason,
        "primary_diagnosis": primary_dx,
        "sample_type": sample_type
    })


df_hits_expanded = df_hits.join(
    df_hits["cases"].apply(extract_core_fields)
)

df_hits_expanded.head(5)

# %%

df_hits_expanded.to_csv("data/metadata/df_hits_expanded.csv")


# %%

###################################################
## plot the columns for the metadata - what's the big dataset look like?
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path

# Ensure output directories exist
Path("./results").mkdir(exist_ok=True)
Path("./figures").mkdir(exist_ok=True)

plot_cols = [
    "sample_type",
    "gleason_score",
    "primary_diagnosis"
]

fig, axes = plt.subplots(1, 3, figsize=(20, 6))

for ax, col in zip(axes, plot_cols):

    counts = (
        df_hits_expanded[col]
        .fillna("Missing")
        .astype(str)
        .value_counts()
    )

    # Create summary table
    summary_df = counts.reset_index()
    summary_df.columns = [col, "count"]

    summary_df["percent"] = (
        100 * summary_df["count"] / summary_df["count"].sum()
    ).round(1)

    # Save CSV
    summary_df.to_csv(
        f"./results/metadata_summary_{col}.csv",
        index=False
    )

    # Plot
    counts.plot(
        kind="bar",
        ax=ax
    )

    # Add count labels above bars
    for container in ax.containers:
        ax.bar_label(
            container,
            fmt="%d",
            padding=3,
            fontsize=8
        )

    ax.set_title(
        f"{col}\n(n={summary_df['count'].sum()})"
    )
    ax.set_xlabel("")
    ax.set_ylabel("Count")
    ax.tick_params(axis="x", rotation=45)

plt.tight_layout()

plt.savefig(
    "./figures/cohort_metadata_summary.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("Saved:")
for col in plot_cols:
    print(f"  ./results/metadata_summary_{col}.csv")

print("  ./figures/cohort_metadata_summary.png")


# %%

###################################################
## get the actual STAR counts data

import requests
import json
from pathlib import Path
import time

# assumes df_hits_expanded already exists OR load from CSV
# df = pd.read_csv("./results/tcga_prad_manifest_expanded.csv")

FILE_IDS = df_hits_expanded["file_id"].tolist()

DOWNLOAD_URL = "https://api.gdc.cancer.gov/data"

OUTDIR = Path("data/raw/expression")
OUTDIR.mkdir(parents=True, exist_ok=True)

def download_file(file_id):
    response = requests.post(
        DOWNLOAD_URL,
        data=json.dumps({"ids": [file_id]}),
        headers={"Content-Type": "application/json"},
        stream=True
    )

    if response.status_code != 200:
        print(f"Failed: {file_id}")
        return

    file_name = response.headers.get("Content-Disposition", file_id)
    out_path = OUTDIR / f"{file_id}.tsv"

    with open(out_path, "wb") as f:
        for chunk in response.iter_content(chunk_size=1024 * 1024):
            if chunk:
                f.write(chunk)

    print(f"Downloaded: {file_id}")

# loop through files
for i, fid in enumerate(FILE_IDS):
    download_file(fid)

    # polite throttling (important for GDC)
    if i % 20 == 0:
        time.sleep(1)

# %%
##########################################
# rename files with submitter id

from pathlib import Path

expr_dir = Path("data/raw/expression")

for _, row in df_hits_expanded.iterrows():

    old_file = expr_dir / f"{row['file_id']}.tsv"
    new_file = expr_dir / f"{row['submitter_id']}.tsv"

    if old_file.exists():
        old_file.rename(new_file)

# %%
#########################################
# from downloaded tsvs, build an annotation table
# contains both ENS gene id and gene name
import pandas as pd
from pathlib import Path

# take one file as reference (all TCGA files share same annotation structure)
example_file = next(expr_dir.glob("*.tsv"))

df_ref = pd.read_csv(example_file, sep="\t", comment="#")

# remove QC rows
df_ref = df_ref[~df_ref["gene_id"].str.startswith("N_")]

# build annotation table
gene_annotation = df_ref[[
    "gene_id",
    "gene_name",
    "gene_type"
]].drop_duplicates()

# save for reuse
out_path = Path("./metadata")
out_path.mkdir(parents=True, exist_ok=True)

gene_annotation.to_csv(out_path / "gene_annotation.csv", index=False)

print(gene_annotation.head())


# %%

##########################################
# pull in all txv expr matrices, extract unstranded col (counts)
# turn this into a vector, and put in a dict with patient_id as varname

import pandas as pd
from pathlib import Path

# extract vector of gene expression counts
# assume all tables are sorted the same, standardized
def load_expression(file_path):
    df = pd.read_csv(file_path, sep="\t", comment="#")

    # remove QC rows
    df = df[~df["gene_id"].str.startswith("N_")]

    # return vector indexed by gene_id
    return df.set_index("gene_id")["tpm_unstranded"]

# build all patients into a dict with key (patient_id) value (GEX vector)
expr_dir = Path("data/raw/expression")

all_expr = {}

for file in expr_dir.glob("*.tsv"):

    patient_id = file.stem  # filename without .tsv

    all_expr[patient_id] = load_expression(file)

# make the df with all patients and GEX
expr_matrix = pd.DataFrame(all_expr)
# expr_matrix.head()

# transpose the table, rows as gene_id, cols as patients
expr_matrix = expr_matrix.T

# %%
###############################################
# make ML table with patients as rows, genes (TPM) as cols, then add metadata cols

import pandas as pd

df_hits_expanded = pd.read_csv("data/metadata/metadata_expanded.csv")

# patient metadata: df_hits_expanded (from gdc extraction)
# add col "label" to metadata: binarizes gleason >=8 (1) or less (0). 
df_hits_expanded["label"] = (df_hits_expanded["gleason_score"] >= 8).astype(int)
df_hits_expanded["label"].value_counts()

# merge GEX df with the 
df_ml = df_hits_expanded.merge(
    expr_matrix,
    left_on="submitter_id",
    right_index=True
)

print("df shape:")
print(df_ml.shape)
df_ml["label"].value_counts()

df_ml_metadata1 = df_ml
df_ml_metadata1.to_csv("data/metadata/df_ml1.csv", index=False)

# %%
################################################
# Run PCA
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
import seaborn as sns

# -----------------------------
# 1. Align metadata
# -----------------------------
df_meta = df_hits_expanded.set_index("submitter_id")
df_meta = df_meta.loc[expr_matrix.index]

# -----------------------------
# 2. RAW matrix (for QC metrics)
# -----------------------------
raw_X = expr_matrix.copy()

# -----------------------------
# 3. TOTAL COUNTS (library size proxy)
# note you are summing TPM, not a good proxy
# -----------------------------
df_meta["total_counts"] = raw_X.sum(axis=1)

# -----------------------------
# 4. MITOCHONDRIAL GENES via gene_annotation
# -----------------------------
mt_genes = gene_annotation[
    gene_annotation["gene_type"].str.contains("Mt", na=False)
]["gene_id"]

# keep only those that exist in matrix (safety)
mt_genes = [g for g in mt_genes if g in raw_X.columns]

# compute percent mito
if len(mt_genes) > 0:
    df_meta["pct_mito"] = raw_X[mt_genes].sum(axis=1) / raw_X.sum(axis=1)
else:
    df_meta["pct_mito"] = np.nan

# -----------------------------
# 5. LOG transform for PCA
# -----------------------------
X = np.log1p(raw_X)

# -----------------------------
# 6. PCA
# -----------------------------
pca = PCA(n_components=2)
X_pca = pca.fit_transform(X)

df_plot = pd.DataFrame(
    X_pca,
    columns=["PC1", "PC2"],
    index=expr_matrix.index
)

# -----------------------------
# 7. merge metadata
# -----------------------------
df_plot = df_plot.join(
    df_meta[[
        "label",
        "gleason_score",
        "sample_type",
        "file_size",
        "total_counts",
        "pct_mito"
    ]]
)

# -----------------------------
# 8. PLOTTING (unchanged style)
# -----------------------------
sns.set(style="white")

fig, axes = plt.subplots(2, 3, figsize=(15, 10))

# label
sns.scatterplot(data=df_plot, x="PC1", y="PC2",
                hue="label",
                palette=["#2b6cb0", "#c53030"],
                s=20, ax=axes[0,0])
axes[0,0].set_title("Gleason, binarized to good vs bad")

# gleason
sns.scatterplot(data=df_plot, x="PC1", y="PC2",
                hue="gleason_score",
                palette="tab10",
                s=20, ax=axes[0,1])
axes[0,1].set_title("Gleason, discrete as reported")

# sample type
sns.scatterplot(data=df_plot, x="PC1", y="PC2",
                hue="sample_type",
                palette="Set2",
                s=20, ax=axes[0,2])
axes[0,2].set_title("Sample type")

# file size
sc1 = axes[1,0].scatter(df_plot["PC1"], df_plot["PC2"],
                        c=df_plot["file_size"],
                        cmap="viridis", s=20)
axes[1,0].set_title("File size")
plt.colorbar(sc1, ax=axes[1,0])

# total counts
sc2 = axes[1,1].scatter(df_plot["PC1"], df_plot["PC2"],
                        c=df_plot["total_counts"],
                        cmap="plasma", s=20)
axes[1,1].set_title("Total STAR counts across all genes")
plt.colorbar(sc2, ax=axes[1,1])

# mito %
sc3 = axes[1,2].scatter(df_plot["PC1"], df_plot["PC2"],
                        c=df_plot["pct_mito"],
                        cmap="magma", s=20)
axes[1,2].set_title("% mitochondrial")
plt.colorbar(sc3, ax=axes[1,2])

plt.tight_layout()
plt.savefig("figures/pca_log1pTPM.png", dpi=300)
plt.show()

# %%






# %%
