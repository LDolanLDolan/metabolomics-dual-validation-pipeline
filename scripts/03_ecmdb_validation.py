# =============================================================================
# Script 03: ECMDB Organism-Specific Validation
# =============================================================================
# Purpose:  Cross-reference ipaPy2 annotations against the E. coli Metabolome
#           Database (ECMDB) to add organism-specific biological confidence.
#           Annotations confirmed in ECMDB are known to occur in E. coli,
#           providing a third independent confidence layer beyond mass matching.
#
# NOTE:     Replace ecmdb.json with the appropriate organism database for
#           non-E. coli datasets. ECMDB available at: https://ecmdb.ca/downloads
#
# Input:    output/ipaPy2_highconf.csv   (from script 02)
#           ecmdb.json                   (download from ecmdb.ca)
#
# Output:   output/ipaPy2_ecmdb_checked.csv  (annotations with ECMDB flag)
# =============================================================================

import pandas as pd
import json
from pathlib import Path

# =============================================================================
# 1. Configuration
# =============================================================================

OUTPUT_DIR    = Path("output")
HIGHCONF_FILE = OUTPUT_DIR / "ipaPy2_highconf.csv"
ECMDB_FILE    = Path("ecmdb.json")          # adjust path if needed
OUTPUT_FILE   = OUTPUT_DIR / "ipaPy2_ecmdb_checked.csv"

# =============================================================================
# 2. Load ECMDB
# =============================================================================

if not ECMDB_FILE.exists():
    raise FileNotFoundError(
        f"ECMDB file not found: {ECMDB_FILE}\n"
        "Download from: https://ecmdb.ca/downloads\n"
        "Select: Full Database → JSON format"
    )

print(f"Loading ECMDB from: {ECMDB_FILE}")

# Try multiple encodings — ECMDB JSON contains special characters
for encoding in ["utf-8", "utf-8-sig", "latin-1"]:
    try:
        with open(ECMDB_FILE, encoding=encoding) as f:
            data = json.load(f)
        print(f"Loaded with encoding: {encoding}")
        break
    except (UnicodeDecodeError, json.JSONDecodeError):
        continue
else:
    raise ValueError("Could not decode ECMDB file — try re-downloading")

# Extract compound names (handle both list and dict structures)
if isinstance(data, list):
    ecmdb_names = set(
        c["name"].strip().lower()
        for c in data
        if isinstance(c, dict) and "name" in c
    )
elif isinstance(data, dict):
    # Some ECMDB versions wrap in a dict
    compounds = data.get("metabolites", data.get("compounds", []))
    ecmdb_names = set(
        c["name"].strip().lower()
        for c in compounds
        if isinstance(c, dict) and "name" in c
    )

print(f"ECMDB compounds loaded: {len(ecmdb_names)}")

# =============================================================================
# 3. Load annotations and cross-reference
# =============================================================================

df = pd.read_csv(HIGHCONF_FILE)
print(f"\nAnnotations to check: {len(df)}")

df["in_ecmdb"] = df["name"].str.strip().str.lower().isin(ecmdb_names)

# Summary
n_confirmed = df["in_ecmdb"].sum()
n_total     = len(df)
pct         = round(n_confirmed / n_total * 100, 1)

print(f"\nResults:")
print(f"  Confirmed in ECMDB: {n_confirmed} / {n_total} ({pct}%)")
print(f"  Not in ECMDB:       {n_total - n_confirmed} / {n_total}")
print(f"\nECMDB-confirmed compounds:")
print(df[df["in_ecmdb"]][["name", "formula", "ppm"]].to_string())

# =============================================================================
# 4. Save
# =============================================================================

df.to_csv(OUTPUT_FILE, index=False)
print(f"\nSaved to: {OUTPUT_FILE}")
print("Column 'in_ecmdb' = True means confirmed E. coli metabolite")
