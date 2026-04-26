# =============================================================================
# Script 01: XCMS Peak Detection and Quality Filtering
# =============================================================================
# Purpose:  Detect and align LC-MS features from raw mzML files using XCMS.
#           Apply quality filters (RT window, intensity threshold) to produce
#           a clean feature matrix for downstream annotation.
#
# Input:    Raw mzML files in data/raw/
# Output:   Intensity matrix CSV → output/intensity_matrix_POS.csv
#
# Reference: Smith et al. (2006) Analytical Chemistry 78(3):779-787
# =============================================================================

library(xcms)
library(MSnbase)

# --- 1. Configuration --------------------------------------------------------

DATA_DIR    <- "data/raw"
OUTPUT_DIR  <- "output"
OUTPUT_FILE <- file.path(OUTPUT_DIR, "intensity_matrix_POS.csv")

# XCMS CentWave parameters (tuned for standard RPLC-MS positive mode)
PPM        <- 15       # mass accuracy tolerance
PEAKWIDTH  <- c(5, 20) # expected peak width range in seconds
SNTHRESH   <- 10       # signal-to-noise threshold
NOISE      <- 1000     # minimum noise level

# Quality filter parameters
RT_MIN     <- 30       # seconds — removes solvent front
RT_MAX     <- 840      # seconds — removes column bleed
INT_THRESH <- 2e6      # minimum mean intensity

# --- 2. Load data ------------------------------------------------------------

cat("Loading mzML files from:", DATA_DIR, "\n")
mzml_files <- list.files(DATA_DIR, pattern = "\\.mzML$",
                          full.names = TRUE, recursive = TRUE)
cat("Found", length(mzml_files), "files\n")

# Build sample metadata from file names
pd <- data.frame(
  sample_name = sub("\\.mzML$", "", basename(mzml_files)),
  sample_group = sub("_[0-9]+$", "", sub("\\.mzML$", "", basename(mzml_files))),
  stringsAsFactors = FALSE
)

raw_data <- readMSData(mzml_files, pdata = new("NAnnotatedDataFrame", pd),
                       mode = "onDisk")
cat("Data loaded:", nrow(pd), "samples\n")

# --- 3. Peak detection -------------------------------------------------------

cat("\nRunning CentWave peak detection...\n")
cwp <- CentWaveParam(
  ppm        = PPM,
  peakwidth  = PEAKWIDTH,
  snthresh   = SNTHRESH,
  noise      = NOISE
)

xdata <- findChromPeaks(raw_data, param = cwp)
cat("Peaks detected:", nrow(chromPeaks(xdata)), "\n")

# --- 4. Peak alignment -------------------------------------------------------

cat("\nAligning peaks across samples (obiwarp)...\n")
xdata <- adjustRtime(xdata, param = ObiwarpParam(binSize = 0.6))

# Group peaks across samples
xdata <- groupChromPeaks(xdata,
  param = PeakDensityParam(
    sampleGroups = pd$sample_group,
    minFraction  = 0.5,
    bw           = 5
  )
)

# Fill missing peaks
xdata <- fillChromPeaks(xdata)

# --- 5. Extract feature matrix -----------------------------------------------

cat("\nExtracting feature matrix...\n")
feat_matrix <- featureValues(xdata, value = "into")
feat_def    <- featureDefinitions(xdata)

cat("Features before filtering:", nrow(feat_matrix), "\n")

# --- 6. Quality filtering ----------------------------------------------------

# RT window filter
rt_keep  <- feat_def$rtmed >= RT_MIN & feat_def$rtmed <= RT_MAX

# Intensity filter — remove features with low mean intensity
mean_int <- rowMeans(feat_matrix, na.rm = TRUE)
int_keep <- mean_int >= INT_THRESH

keep     <- rt_keep & int_keep
feat_matrix_filt <- feat_matrix[keep, ]
feat_def_filt    <- feat_def[keep, ]

cat("After RT filter (", RT_MIN, "-", RT_MAX, "s):", sum(rt_keep), "\n")
cat("After intensity filter (>", INT_THRESH, "):", sum(keep), "\n")

# --- 7. Save output ----------------------------------------------------------

dir.create(OUTPUT_DIR, showWarnings = FALSE)

out <- data.frame(
  feature_id = rownames(feat_matrix_filt),
  mz         = feat_def_filt$mzmed,
  rt         = feat_def_filt$rtmed,
  feat_matrix_filt
)

write.csv(out, OUTPUT_FILE, row.names = FALSE)
cat("\nSaved", nrow(out), "features to:", OUTPUT_FILE, "\n")
cat("Done.\n")
