# ==============================================================================
# Script: 03_baySeq_Tissue_Specific_Expression.R
# Purpose: Identify tissue-associated expression patterns using baySeq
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
# In the baySeq analysis, these tissues are referred to as:
#
#   iGM  = rGM
#   vGM  = vGM
#   vbBM = vbBM
#   vdBM = vdBM
#   mic  = vMIC
#
# This script assumes that 02_TCC_Normalization.R has already been run and
# that data, tcc, norm_count.Mg, and TCC_result are available.
# ==============================================================================


# ==============================================================================
# 1. Load required packages
# ==============================================================================

suppressPackageStartupMessages({
  library(parallel)
  library(baySeq)
  library(dplyr)
  library(tibble)
})


# ==============================================================================
# 2. Prepare count data for baySeq
# ==============================================================================

countData <- as.matrix(data)
countData <- round(countData)

colnames(countData) <- c(
  "iGM_1", "iGM_2", "iGM_3",
  "vGM_1", "vGM_2", "vGM_3",
  "vbBM_1", "vbBM_2", "vbBM_3",
  "vdBM_1", "vdBM_2", "vdBM_3",
  "mic_1", "mic_2", "mic_3"
)

replicates <- factor(
  c(
    rep("iGM", 3),
    rep("vGM", 3),
    rep("vbBM", 3),
    rep("vdBM", 3),
    rep("mic", 3)
  ),
  levels = c("iGM", "vGM", "vbBM", "vdBM", "mic")
)


# ==============================================================================
# 3. Define expression models
# ==============================================================================

groups <- list(
  NDE = factor(rep("non", 15)),
  GM = factor(c(
    rep("GM", 6),
    rep("other", 9)
  )),
  BM = factor(c(
    rep("other", 6),
    rep("BM", 6),
    rep("other", 3)
  )),
  All = factor(c(
    rep("iGM", 3),
    rep("vGM", 3),
    rep("vbBM", 3),
    rep("vdBM", 3),
    rep("mic", 3)
  ))
)

CD <- new(
  "countData",
  data = countData,
  replicates = replicates,
  groups = groups
)


# ==============================================================================
# 4. Set library sizes using TCC normalization factors
# ==============================================================================

libsizes(CD) <- colSums(countData) * tcc$norm.factors


# ==============================================================================
# 5. Estimate prior distributions and posterior likelihoods
# ==============================================================================

cl <- makeCluster(12)

CD <- suppressWarnings(
  getPriors.NB(
    CD,
    samplesize = 10^5,
    estimation = "QL",
    cl = cl
  )
)

CD <- getLikelihoods(
  CD,
  pET = "BIC",
  nullData = FALSE,
  cl = cl
)


# ==============================================================================
# 6. Extract posterior probabilities and expression orderings
# ==============================================================================

param_narabi <- c("NDE", "GM", "BM", "All")

out <- list()

out$PP <- exp(CD@posteriors)

out$MAP <- param_narabi[
  max.col(out$PP)
]

orderings <- NULL

for (i in 1:length(out$MAP)) {
  orderings <- append(
    orderings,
    as.character(
      CD@orderings[
        i,
        max.col(out$PP)[i]
      ]
    )
  )
}


# ==============================================================================
# 7. Combine baySeq and TCC results
# ==============================================================================

tcc.dat <- as.data.frame(norm_count.Mg) %>%
  rownames_to_column("gene_id") %>%
  left_join(TCC_result) %>%
  dplyr::select(-a.value, -m.value)

tmp <- cbind(
  gene = rownames(countData),
  out$PP,
  MAP = out$MAP,
  orderings
)

tmp <- as.data.frame(tmp) %>%
  left_join(
    tcc.dat,
    by = c("gene" = "gene_id")
  )

write.table(
  tmp,
  file = "bayseq_values.txt",
  sep = "\t",
  append = FALSE,
  quote = FALSE,
  row.names = FALSE
)