# Dual-Method Metabolite Annotation Pipeline

**A reproducible LC-MS metabolomics pipeline with built-in confidence validation through cross-method annotation convergence.**

> *When two independent probabilistic annotation methods agree on a compound identity, confidence in that annotation is substantially higher than either method alone.*

---

## What This Pipeline Does

Untargeted LC-MS metabolomics produces thousands of spectral features. The biological identity of each feature must be inferred — and that inference is uncertain. A single annotation method can produce false positives.

This pipeline addresses that problem by running **two independent probabilistic annotation methods** on the same dataset and intersecting their outputs. Compounds confirmed by both methods form a **dual-validated high-confidence set** — a principled approach to increasing annotation confidence without requiring MS² fragmentation data.

```
Raw mzML files
      ↓
   XCMS (R)
   Peak detection & alignment
      ↓
   Quality Filter
   RT window · Intensity threshold
      ↓
      ├──────────────────────────────┐
   R IPA                        ipaPy2 (Python)
   Bayesian annotation          Probabilistic annotation
   Full feature set             Top 1000 features · ≤5 ppm
      │                              │
      └──────────┬───────────────────┘
                 ↓
        Dual-Method Convergence
        Intersection of both outputs
                 ↓
        High-Confidence Annotation Set
                 ↓
        ECMDB Organism Validation
        E. coli-specific metabolome check
                 ↓
        KEGG Pathway Connections
        Biochemical network mapping
```

---

## Key Results (E. coli demonstration dataset)

| Stage | Count |
|-------|-------|
| Raw features detected (XCMS) | 1,976 |
| After quality filtering | 1,133 |
| R IPA annotations | 696 |
| ipaPy2 high-confidence (≤5 ppm) | 147 |
| **Dual-validated (both methods)** | **21** |
| ECMDB confirmed (E. coli metabolome) | 79 / 147 (54%) |

The 21 dual-validated compounds are dominated by amino acids (62%) and nucleosides (33%) — biologically coherent with actively growing *E. coli*.

---

## Why Two Methods?

| Single method | Dual-method convergence |
|--------------|------------------------|
| False positives from mass degeneracy | Filtered out — appear in one method only |
| Implementation-specific artefacts | Filtered out — not reproduced independently |
| Uncertain rankings | Confirmed — both methods independently agree |
| Requires MS² to validate | Not required — method agreement is the filter |

The convergence rate (14.3% of ipaPy2 high-confidence set) quantifies the false positive burden in single-method annotation on this dataset.

---

## Repository Structure

```
metabolomics_pipeline/
├── README.md                          # This file
├── scripts/
│   ├── 01_xcms_preprocessing.R        # Peak detection & alignment
│   ├── 02_ipapy2_annotation.py        # ipaPy2 probabilistic annotation
│   ├── 03_ecmdb_validation.py         # ECMDB organism-specific check
│   ├── 04_dual_method_convergence.py  # Cross-method intersection
│   └── 05_pathway_connections.py      # KEGG pathway mapping
├── output/                            # Generated CSVs (gitignored except examples)
│   ├── ipaPy2_highconf.csv            # 147 high-confidence annotations
│   ├── dual_method_overlap.csv        # 21 dual-validated compounds
│   └── ipaPy2_ecmdb_checked.csv       # ECMDB validation results
├── docs/
│   ├── methods_note_draft.docx        # Draft technical note
│   └── pipeline_overview.png         # Workflow diagram
└── data/
    └── placeholder/                   # Download instructions for raw data
        └── DOWNLOAD.md
```

---

## Requirements

### R
```r
install.packages("BiocManager")
BiocManager::install("xcms")
BiocManager::install("MSnbase")
```

### Python
```bash
pip install ipaPy2 pandas molmass
```

---

## Data

Raw data: Del Carratore et al., *Zenodo* DOI: [10.5281/zenodo.3414903](https://doi.org/10.5281/zenodo.3414903)

Download and place mzML files in `data/raw/` before running scripts.

---

## Usage

Run scripts in order:

```bash
# Step 1: Peak detection (R)
Rscript scripts/01_xcms_preprocessing.R

# Step 2: ipaPy2 annotation (Python)
python scripts/02_ipapy2_annotation.py

# Step 3: ECMDB validation (Python)
python scripts/03_ecmdb_validation.py

# Step 4: Dual-method convergence (Python)
python scripts/04_dual_method_convergence.py

# Step 5: Pathway connections (Python)
python scripts/05_pathway_connections.py
```

---

## Adapting to Your Own Data

This pipeline is **dataset-agnostic**. To use with your own LC-MS data:

1. Replace mzML files in `data/raw/`
2. Adjust XCMS parameters in `01_xcms_preprocessing.R` for your instrument
3. Replace `DB_updated.csv` with your target organism's database
4. Replace `ecmdb.json` with the appropriate organism metabolome database
5. Run all scripts in order

The dual-method convergence step (script 04) requires no modification — it works on any two annotation outputs with a `name` column.

---

## Citation

If you use this pipeline, please cite:

- Del Carratore F et al. (2022). ipaPy2. GitHub: francescodc87/ipaPy2
- Smith CA et al. (2006). XCMS. *Analytical Chemistry* 78(3):779–787
- Wishart DS et al. (2022). HMDB 5.0. *Nucleic Acids Research* 50(D1):D622–D631

---

## Author

Pipeline developed as part of MSc Medical Genomics research.  
GitHub: [LDolanLDolan](https://github.com/LDolanLDolan)

---

## Licence

MIT — free to use and adapt with attribution.
