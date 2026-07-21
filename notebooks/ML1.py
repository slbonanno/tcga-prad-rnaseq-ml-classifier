# first shot ot gleason ML
# readin from directory

# if necessary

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
# [1] LOAD
# using config and standardize path defs
# ============================================================

with open("config/config.yaml", "r") as f:
    config = yaml.safe_load(f)

PROJECT_ID = config["tcga"]["project_id"]

# Output location for manifest
PROCESSED_DIR = Path(config["paths"]["data_processed"])
PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
MANIFEST_DIR = Path(config["paths"]["manifest"])
MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
METADATA_DIR = Path(config["paths"]["metadata"])
METADATA_DIR.mkdir(parents=True, exist_ok=True)

DATA_PATH = PROCESSED_DIR / "expr_matrix_TPM.csv"
METADATA_PATH = METADATA_DIR / "df_hits_expanded.csv"


expr_matrix = pd.read_csv(DATA_PATH)
expr_matrix.head()

df_ml_metadata1 = pd.read_csv(METADATA_PATH)
df_ml_metadata1.head()

# %%

# ============================================================
# [2] ML framing, filtering
# X is features (genes), y is metadata that contains key variable: "Label" (which is Gleason binarized)
# if removing samples from metadata, need to remove from expr_matrix too, because you are converting to vectors
# ============================================================
import numpy as np

# filter metadata for tumor samples only. this df has gleason score
df_ml_metadata1 = df_ml_metadata1[df_ml_metadata1["sample_type"] == "Primary Tumor"]

# align expression matrix
expr_matrix = expr_matrix.loc[df_ml_metadata1.index]

# define features
X = np.log1p(expr_matrix)

# labels (now safe)
y = df_ml_metadata1["label"]

# feature selection
gene_var = X.var(axis=0)
top_genes = gene_var.sort_values(ascending=False).head(5000).index

X = X[top_genes]

# %%

# ============================================================
# [4] sklearn to split data
# keep only most variable genes
# clarify why this is important in ML algorithm
# ============================================================

from sklearn.model_selection import train_test_split

X_train, X_test, y_train, y_test = train_test_split(
    X, y,
    test_size=0.2,
    random_state=42,
    stratify=y # distributes data, keeping roughly same gleason label amounts in each test and train
)

# %%



### YOU ARE HERE - LEARN WHAT THE ARGUMENTS ARE
# CHANGE TO GENE NAMES




# ============================================================
# [5] train ML model - logistic regression
# works well for high-dimensional gene data
# interpretable (gene weights)
# standard baseline in genomics
# ============================================================

from sklearn.linear_model import LogisticRegression

model = LogisticRegression(
    max_iter=5000,
    penalty="l2",
    solver="lbfgs"
)

model.fit(X_train, y_train)

# %%

# ============================================================
# [6] train ML model - logistic regression
# predicts binary clinical outcome (Gleason high vs low)
# high-dimensional gene expression input (X_train)
# learns weighted gene signature associated with disease state
# interpretable linear baseline model for genomics
# ============================================================

from sklearn.metrics import classification_report, roc_auc_score, confusion_matrix

y_pred = model.predict(X_test)
y_prob = model.predict_proba(X_test)[:, 1]

print("ROC-AUC:", roc_auc_score(y_test, y_prob))
print("\nClassification report:\n", classification_report(y_test, y_pred))
print("\nConfusion matrix:\n", confusion_matrix(y_test, y_pred))

# %% 

# ============================================================
# [7] Interpret genes
# predicts binary clinical outcome (Gleason high vs low)
# high-dimensional gene expression input (X_train)
# learns weighted gene signature associated with disease state
# interpretable linear baseline model for genomics
# ============================================================

import pandas as pd

coef = pd.Series(model.coef_[0], index=X_train.columns)

top_positive = coef.sort_values(ascending=False).head(20)
top_negative = coef.sort_values().head(20)

print("\nTop genes associated with HIGH Gleason:")
print(top_positive)

print("\nTop genes associated with LOW Gleason:")
print(top_negative)

# %%

import matplotlib.pyplot as plt

top = pd.concat([top_positive, top_negative])

plt.figure(figsize=(8,6))
top.sort_values().plot(kind="barh")
plt.title("Top predictive genes (logistic regression)")
plt.tight_layout()
plt.savefig("figures/ML_logReg1Prelim.png", dpi=300)
plt.show()



# %%
