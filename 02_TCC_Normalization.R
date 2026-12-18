# ==============================================================================
# Script: 02_TCC_Normalization.R
# Purpose: Perform low-count filtering and TCC/TMM normalization for
#          tissue-specific bulk RNA-seq analysis
# Author: Shunji Nakamura et al.
#
# Note on sample names:
# This script retains the original sample names used during the analysis.
# These names differ from the terminology used in the manuscript:
#
#   siGM  = rGM   (reproductive-phase groove meristem)
#   svGM  = vGM   (vegetative-phase groove meristem)
#   svbBM = vbBM  (vegetative basal region of the basal meristem)
#   svdBM = vdBM  (vegetative distal region of the basal meristem)
#   svco  = vMIC  (vegetative microcotyledon)
#
# ==============================================================================


# ==============================================================================
# 1. Load required packages
# ==============================================================================

suppressPackageStartupMessages({
  library(TCC)
})


# ==============================================================================
# 2. Load raw count data
# ==============================================================================

load("data/rc.RData")


# ==============================================================================
# 3. Prepare count data
# ==============================================================================

data <- rc$rawcount[
  expressed.Mg,
  c(
    "siGM1", "siGM2", "siGM3",
    "svGM1", "svGM2", "svGM4",
    "svbBM1", "svbBM3", "svbBM4",
    "svdBM1", "svdBM3", "svdBM4",
    "svco1", "svco3", "svco4"
  )
]

cl_TCC <- as.factor(c(
  "iGM", "iGM", "iGM",
  "vGM", "vGM", "vGM",
  "vbBM", "vbBM", "vbBM",
  "vdBM", "vdBM", "vdBM",
  "mic", "mic", "mic"
))

design <- model.matrix(~ cl_TCC)


# ==============================================================================
# 4. Low-count filtering and TCC/TMM normalization
# ==============================================================================

tcc <- new(
  "TCC",
  data,
  cl_TCC
)

tcc <- filterLowCountGenes(
  tcc,
  low.count = 3
)

tcc <- calcNormFactors(
  tcc,
  norm.method = "tmm",
  test.method = "edger",
  iteration = 3,
  FDR = 0.1,
  floorPDEG = 0.05,
  design = design,
  coef = c(2:5)
)

norm_count.Mg <- getNormalizedData(tcc)


# ==============================================================================
# 5. TCC/edgeR differential-expression statistics
# ==============================================================================

set.seed(2023)

tcc <- estimateDE(
  tcc,
  test.method = "edger",
  FDR = 0.05
)

TCC_result <- getResult(
  tcc,
  sort = FALSE
)