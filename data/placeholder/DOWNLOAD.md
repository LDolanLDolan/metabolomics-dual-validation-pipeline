# Data Download Instructions

Raw data for the demonstration analysis is not included in this repository
due to file size. Download from:

## LC-MS Dataset (E. coli)

**Source:** Del Carratore et al., Zenodo  
**DOI:** https://doi.org/10.5281/zenodo.3414903  
**Download:** Supplementary_data_3 → raw_data_POS (mzML files)

Place downloaded mzML files in: `data/raw/`

## ECMDB (E. coli Metabolome Database)

**Source:** https://ecmdb.ca/downloads  
**Download:** Full Database → JSON format  
**Filename:** ecmdb.json  

Place in project root: `ecmdb.json`

## Database files (DB_updated.csv, adducts.csv)

These are provided in `output/` — generated from the Zenodo supplementary
data using the R script `updating_DB_based_on_standards.R` from
Supplementary_data_1 of the Zenodo deposit.
