"""
One-off recovery script — run once, after re-running notebook 01's query cells
(through the updated `extract_core_fields` step) so that
data/metadata/df_hits_expanded.csv has the corrected sample-level `submitter_id`
column and the new `case_submitter_id` column.

What this does:
  1. Loads the corrected metadata.
  2. For patients with only one sample (the ~442 unaffected ones): renames
     their already-downloaded file from the old case-level name to the
     correct sample-level name. No network call needed.
  3. For patients with multiple samples (the ~55 affected ones): deletes
     whatever ambiguous file currently sits under the old case-level name
     (we can't know which sample it actually is - tumor or normal - since
     the original bug silently overwrote one with the other), then
     re-downloads every sample file_id for those patients fresh and names
     each one correctly.

Run from the project root: python3 recover_sample_filenames.py
"""

import json
import time
from pathlib import Path

import pandas as pd
import requests
import yaml

with open("config/config.yaml", "r") as f:
    config = yaml.safe_load(f)

RAW_DIR = Path(config["paths"]["data_raw"])
EXPR_RAW_DIR = RAW_DIR / "expression"
METADATA_DIR = Path(config["paths"]["metadata"])

df = pd.read_csv(METADATA_DIR / "df_hits_expanded.csv")

required_cols = {"case_submitter_id", "submitter_id", "file_id"}
missing_cols = required_cols - set(df.columns)
if missing_cols:
    raise RuntimeError(
        f"df_hits_expanded.csv is missing columns {missing_cols}. "
        "Re-run notebook 01's query/extraction cells (with the sample-level "
        "submitter_id fix) before running this recovery script."
    )

assert df["submitter_id"].duplicated().sum() == 0, \
    "submitter_id still has duplicates - metadata wasn't regenerated with the fix. Stop and check."

dup_case_counts = df["case_submitter_id"].value_counts()
affected_cases = set(dup_case_counts[dup_case_counts > 1].index)

df_unaffected = df[~df["case_submitter_id"].isin(affected_cases)]
df_affected = df[df["case_submitter_id"].isin(affected_cases)]

print(f"{len(df_unaffected)} samples from unaffected (single-sample) patients: renaming only")
print(f"{len(df_affected)} samples from {len(affected_cases)} affected (multi-sample) patients: re-downloading")

# ------------------------------------------------------------------
# Step 1: rename in place for unaffected patients (no download needed)
# ------------------------------------------------------------------
renamed, missing_old_file = 0, []

for _, row in df_unaffected.iterrows():
    old_file = EXPR_RAW_DIR / f"{row['case_submitter_id']}.tsv"
    new_file = EXPR_RAW_DIR / f"{row['submitter_id']}.tsv"
    if old_file.exists():
        if old_file != new_file:
            old_file.rename(new_file)
        renamed += 1
    elif not new_file.exists():
        missing_old_file.append(row["case_submitter_id"])

print(f"Renamed {renamed} files in place")
if missing_old_file:
    print(f"WARNING: {len(missing_old_file)} unaffected samples had no file under the "
          f"expected old name and aren't already correctly named either - "
          f"these will need a manual look: {missing_old_file[:10]}")

# ------------------------------------------------------------------
# Step 2: delete ambiguous files, re-download affected patients' samples
# ------------------------------------------------------------------
for case_id in affected_cases:
    ambiguous_file = EXPR_RAW_DIR / f"{case_id}.tsv"
    if ambiguous_file.exists():
        ambiguous_file.unlink()

DOWNLOAD_URL = "https://api.gdc.cancer.gov/data"

def download_file(file_id, out_path):
    response = requests.post(
        DOWNLOAD_URL,
        data=json.dumps({"ids": [file_id]}),
        headers={"Content-Type": "application/json"},
        stream=True,
    )
    if response.status_code != 200:
        print(f"  FAILED: {file_id} (status {response.status_code})")
        return False
    with open(out_path, "wb") as f:
        for chunk in response.iter_content(chunk_size=1024 * 1024):
            if chunk:
                f.write(chunk)
    return True

failed = []
for i, row in enumerate(df_affected.itertuples(index=False)):
    out_path = EXPR_RAW_DIR / f"{row.submitter_id}.tsv"
    ok = download_file(row.file_id, out_path)
    if not ok:
        failed.append(row.submitter_id)
    if i % 20 == 0:
        time.sleep(1)

print(f"Re-downloaded {len(df_affected) - len(failed)} of {len(df_affected)} affected files")
if failed:
    print(f"FAILED downloads ({len(failed)}): {failed}")

# ------------------------------------------------------------------
# Final verification
# ------------------------------------------------------------------
present = set(f.stem for f in EXPR_RAW_DIR.glob("*.tsv"))
expected = set(df["submitter_id"])
still_missing = expected - present

print(f"\\nFinal check: {len(present)} files present, {len(expected)} expected")
if still_missing:
    print(f"STILL MISSING ({len(still_missing)}): {sorted(still_missing)}")
else:
    print("All samples accounted for. Safe to proceed to notebook 02.")
