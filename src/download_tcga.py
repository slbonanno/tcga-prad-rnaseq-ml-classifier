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

filters = {
    "op": "and",
    "content": [
        {
            "op": "=",
            "content": {
                "field": "cases.project.project_id",
                "value": PROJECT_ID
            }
        },
        {
            "op": "=",
            "content": {
                "field": "data_category",
                "value": "Transcriptome Profiling"
            }
        },
        {
            "op": "=",
            "content": {
                "field": "data_type",
                "value": "Gene Expression Quantification"
            }
        },
        {
            "op": "=",
            "content": {
                "field": "analysis.workflow_type",
                "value": "STAR - Counts"
            }
        }
    ]
}

params = {
    "filters": json.dumps(filters),
    "format": "JSON",
    "size": "5000"   # small batch for testing
}

# ============================================================
# [3] EXECUTE API REQUEST
# ============================================================
# This hits the GDC REST API and returns metadata JSON
# ============================================================
import pprint

print("Querying GDC API for TCGA-PRAD files...")

response = requests.get(GDC_ENDPOINT, params=params)

if response.status_code != 200:
    raise Exception(f"GDC request failed: {response.status_code}")

data = response.json()

hits = data["data"]["hits"]

pprint.pp(hits[0])

print(f"Retrieved {len(hits)} files")

# ============================================================
# [4] PARSE RESPONSE INTO STRUCTURED MANIFEST
# ============================================================
# We extract only the fields needed for downstream download:
#   - file_id (used for download API)
#   - file_name
#   - sample type info
# ============================================================

manifest = []

for h in hits:
    manifest.append({
        "file_id": h.get("file_id"),
        "file_name": h.get("file_name"),
        "data_type": h.get("data_type"),
        "data_format": h.get("data_format"),
        "submitter_id": h.get("submitter_id"),
    })

print(f"Parsed {len(manifest)} entries")

# ============================================================
# [5] SAVE MANIFEST
# ============================================================
# This file is the *reproducible contract* for downloading data.
# Anyone can re-run download using this file alone.
# ============================================================

with open(MANIFEST_PATH, "w") as f:
    json.dump(manifest, f, indent=2)

print(f"Manifest saved to: {MANIFEST_PATH}")

# ============================================================
# DONE
# ============================================================