# =============================================================================
# Script 04: Dual-Method Annotation Convergence
# =============================================================================
# Purpose:  Compute the intersection of annotations produced independently by
#           R IPA and ipaPy2. Compounds confirmed by both methods have higher
#           confidence than either method alone — method agreement acts as an
#           independent corroborating filter without requiring MS² data.
#
# Theory:   If two probabilistic annotation methods are conditionally
#           independent given the true compound identity, their agreement
#           constitutes independent evidence analogous to experimental
#           replication. The convergence rate quantifies the false positive
#           burden in single-method annotation on a given dataset.
#
# Input:    output/Final_annotations.csv    (R IPA results)
#           output/ipaPy2_highconf.csv       (ipaPy2 high-confidence set)
#
# Output:   output/dual_method_overlap.csv  (21 dual-validated compounds)
#           output/convergence_report.txt   (summary statistics)
# =============================================================================

import pandas as pd
from pathlib import Path

# =============================================================================
# 1. Configuration
# =============================================================================

OUTPUT_DIR    = Path("output")
R_IPA_FILE    = OUTPUT_DIR / "Final_annotations.csv"
IPAPY2_FILE   = OUTPUT_DIR / "ipaPy2_highconf.csv"
OVERLAP_FILE  = OUTPUT_DIR / "dual_method_overlap.csv"
REPORT_FILE   = OUTPUT_DIR / "convergence_report.txt"

# =============================================================================
# 2. Load both annotation sets
# =============================================================================

r_ipa = pd.read_csv(R_IPA_FILE)
ipy2  = pd.read_csv(IPAPY2_FILE)

print(f"R IPA annotations:    {len(r_ipa)} rows")
print(f"ipaPy2 annotations:   {len(ipy2)} rows")

# =============================================================================
# 3. Normalise compound names
# =============================================================================
# Simple normalisation: lowercase + strip whitespace
# For production use, consider InChIKey or SMILES matching to catch synonyms

def normalise(series):
    return series.dropna().str.strip().str.lower()

r_names   = set(normalise(r_ipa["name"]))
ipy_names = set(normalise(ipy2["name"]))

# =============================================================================
# 4. Compute convergence
# =============================================================================

overlap       = r_names & ipy_names
r_only        = r_names - ipy_names
ipy2_only     = ipy_names - r_names

convergence_rate_ipy2 = len(overlap) / len(ipy_names) * 100
convergence_rate_r    = len(overlap) / len(r_names) * 100

print(f"\n--- Convergence Results ---")
print(f"R IPA unique compounds:    {len(r_names)}")
print(f"ipaPy2 unique compounds:   {len(ipy_names)}")
print(f"Overlap (both methods):    {len(overlap)}")
print(f"R IPA only:                {len(r_only)}")
print(f"ipaPy2 only:               {len(ipy2_only)}")
print(f"Convergence rate (vs ipaPy2 set): {convergence_rate_ipy2:.1f}%")
print(f"Convergence rate (vs R IPA set):  {convergence_rate_r:.1f}%")

print(f"\nDual-validated compounds:")
for n in sorted(overlap):
    print(f"  ✓ {n}")

# =============================================================================
# 5. Save outputs
# =============================================================================

overlap_df = pd.DataFrame(sorted(overlap), columns=["compound"])
overlap_df.to_csv(OVERLAP_FILE, index=False)
print(f"\nSaved {len(overlap)} compounds to: {OVERLAP_FILE}")

report = f"""Dual-Method Annotation Convergence Report
==========================================
R IPA annotations (unique compounds):    {len(r_names)}
ipaPy2 annotations (unique compounds):   {len(ipy_names)}

Overlap (confirmed by both methods):     {len(overlap)}
R IPA only:                              {len(r_only)}
ipaPy2 only:                             {len(ipy2_only)}

Convergence rate vs ipaPy2 set:          {convergence_rate_ipy2:.1f}%
Convergence rate vs R IPA set:           {convergence_rate_r:.1f}%

Interpretation:
  The {len(overlap)} dual-validated compounds are confirmed independently by two
  probabilistic annotation methods. These represent the highest-confidence
  annotations in the dataset without requiring MS2 fragmentation data.
  
  The {convergence_rate_ipy2:.1f}% convergence rate indicates that approximately
  {100-convergence_rate_ipy2:.1f}% of ipaPy2 high-confidence annotations are
  method-specific and should be treated with lower confidence.

Dual-validated compounds:
{chr(10).join(f'  - {n}' for n in sorted(overlap))}
"""

with open(REPORT_FILE, "w") as f:
    f.write(report)
print(f"Report saved to: {REPORT_FILE}")
