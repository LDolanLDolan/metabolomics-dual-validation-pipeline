# =============================================================================
# Script 02: ipaPy2 Probabilistic Annotation
# =============================================================================
# Purpose:  Annotate LC-MS features using ipaPy2 (Python implementation of
#           Integrated Probabilistic Annotation). Applies Bayesian posterior
#           probability ranking over candidate metabolite identities.
#
# Input:    output/intensity_matrix_POS.csv  (from script 01)
#           output/DB_updated.csv            (HMDB-derived compound database)
#           output/adducts.csv               (adduct table)
#
# Output:   output/ipa_results_final.csv     (full annotation results)
#           output/ipaPy2_highconf.csv        (≤5 ppm high-confidence set)
#
# Reference: Del Carratore et al. (2022) ipaPy2, GitHub: francescodc87/ipaPy2
# =============================================================================

import pandas as pd
from pathlib import Path
from molmass import Formula as MolFormula
from ipaPy2 import ipa

# =============================================================================
# 1. Configuration
# =============================================================================

PROJECT_ROOT  = Path(".")
OUTPUT_DIR    = PROJECT_ROOT / "output"

INPUT_FILE    = OUTPUT_DIR / "pos_top1000_ipa_format.csv"
DB_FILE       = OUTPUT_DIR / "DB_updated.csv"
ADDUCTS_FILE  = OUTPUT_DIR / "adducts.csv"
RESULTS_FILE  = OUTPUT_DIR / "ipa_results_final.csv"
HIGHCONF_FILE = OUTPUT_DIR / "ipaPy2_highconf.csv"

PPM_TOLERANCE  = 10   # mass tolerance for annotation
PPM_CONFIDENCE = 5    # post-filtering threshold for high-confidence set
TOP_N_FEATURES = 1000 # number of features to annotate

# =============================================================================
# 2. Load and validate files
# =============================================================================

for f in [INPUT_FILE, DB_FILE, ADDUCTS_FILE]:
    if not f.exists():
        raise FileNotFoundError(f"Missing required file: {f}")

df_ipa     = pd.read_csv(INPUT_FILE)
DB         = pd.read_csv(DB_FILE)
adductsAll = pd.read_csv(ADDUCTS_FILE, dtype=str, keep_default_na=False)

print(f"Input features:  {df_ipa.shape[0]}")
print(f"DB compounds:    {DB.shape[0]}")

# =============================================================================
# 3. Clean database columns
# =============================================================================

DB.columns         = DB.columns.str.strip()
adductsAll.columns = adductsAll.columns.str.strip()

rename_map = {"Formula": "formula", "Name": "name",
              "Names": "names", "KEGG.id": "kegg_id"}
DB = DB.rename(columns={k: v for k, v in rename_map.items() if k in DB.columns})
DB = DB.loc[:, ~DB.columns.duplicated()]

# Build required columns
if "HMDBid" in DB.columns:
    DB["id"] = DB["HMDBid"].astype(str)
elif "name" in DB.columns:
    DB["id"] = DB["name"].astype(str)

for col, default in [("adductsPos", "M+H"), ("adductsNeg", ""),
                     ("MS2", ""), ("reactions", "")]:
    if col not in DB.columns:
        DB[col] = default

if "pk" not in DB.columns:
    DB["pk"] = range(1, len(DB) + 1)

# =============================================================================
# 4. Validate molecular formulas
# =============================================================================

def is_valid_formula(f):
    try:
        if not f or str(f).strip() in ("", "nan"):
            return False
        MolFormula(str(f).strip()).isotope.mass
        return True
    except Exception:
        return False

DB["_valid"] = DB["formula"].apply(is_valid_formula)
n_removed    = (~DB["_valid"]).sum()
DB           = DB[DB["_valid"]].drop(columns=["_valid"]).reset_index(drop=True)
print(f"DB after formula validation: {len(DB)} rows ({n_removed} removed)")

# =============================================================================
# 5. Clean adducts table
# =============================================================================

required_cols = ["name", "calc", "Charge", "Mult", "Mass",
                 "Ion_mode", "Formula_add", "Formula_ded", "Multi"]
missing = [c for c in required_cols if c not in adductsAll.columns]
if missing:
    raise ValueError(f"adducts.csv missing columns: {missing}")

for col in ["Formula_add", "Formula_ded"]:
    adductsAll[col] = (adductsAll[col].fillna("").astype(str).str.strip()
                       .replace({"H0": "", "nan": ""}))

for col in ["Charge", "Mult", "Mass", "Multi"]:
    adductsAll[col] = pd.to_numeric(adductsAll[col], errors="coerce")

# =============================================================================
# 6. Run simpleIPA
# =============================================================================

print(f"\nRunning simpleIPA on {len(df_ipa)} features...")
print("This may take several minutes...")

result = ipa.simpleIPA(
    df         = df_ipa.reset_index(drop=True),
    ionisation = 1,           # positive mode
    DB         = DB.reset_index(drop=True),
    adductsAll = adductsAll.reset_index(drop=True),
    ppm        = PPM_TOLERANCE
)

# =============================================================================
# 7. Parse and save results
# =============================================================================

if isinstance(result, dict):
    rows = []
    for feature_id, annotations in result.items():
        if annotations is None:
            continue
        if isinstance(annotations, pd.DataFrame):
            df_ann = annotations.copy()
            df_ann.insert(0, "feature_id", feature_id)
            rows.append(df_ann)
    final_df = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
elif isinstance(result, pd.DataFrame):
    final_df = result
else:
    final_df = pd.DataFrame()

if len(final_df) > 0:
    final_df.to_csv(RESULTS_FILE, index=False)
    print(f"\nSaved {len(final_df)} annotation rows to: {RESULTS_FILE}")
else:
    print("No annotations produced — check input format")
    exit(1)

# =============================================================================
# 8. Extract high-confidence set (≤ PPM_CONFIDENCE ppm)
# =============================================================================

known = final_df[final_df["id"] != "Unknown"].copy()
known["ppm_abs"] = known["ppm"].abs()
best  = known.sort_values("ppm_abs").drop_duplicates("name")
best_tight = best[best["ppm_abs"] <= PPM_CONFIDENCE]

best_tight.to_csv(HIGHCONF_FILE, index=False)

print(f"\nHigh-confidence annotations (≤{PPM_CONFIDENCE} ppm): {len(best_tight)}")
print(best_tight[["name", "formula", "adduct", "ppm", "id"]].head(20).to_string())
print(f"\nSaved to: {HIGHCONF_FILE}")
