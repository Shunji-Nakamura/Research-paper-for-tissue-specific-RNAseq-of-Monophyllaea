# ==============================================================================
# Script: 01_Data_Preparation_and_QC.R
# Purpose: Prepare tissue-specific bulk RNA-seq data and assess sample
#          relationships using PCA and hierarchical clustering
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
  library(ggplot2)
  library(ggfortify)
})

sessionInfo()


# ==============================================================================
# 2. Load expression data
# ==============================================================================

TPM <- read.table(
  "data/TPM.txt",
  header = TRUE,
  check.names = FALSE,
  row.names = 1
)


# ==============================================================================
# 3. Define tissue groups and biological replicates
# ==============================================================================

# Original sample indices used in the analysis
siGM <- c(1, 2, 3)
svbBM <- c(4, 5, 6)
svco <- c(7, 8, 9)
svdBM <- c(10, 11, 12)
svGM <- c(13, 14, 15)

sample <- rep(NA_character_, ncol(TPM))
sample[siGM] <- "siGM"
sample[svGM] <- "svGM"
sample[svbBM] <- "svbBM"
sample[svdBM] <- "svdBM"
sample[svco] <- "svco"

plant <- rep(1:3, 5)


# ==============================================================================
# 4. Identify expressed genes
# ==============================================================================

# A gene is retained when both the mean and median TPM are >= 1
# in at least one tissue.

siGM.exp <- rownames(TPM)[
  apply(TPM[, siGM, drop = FALSE], 1, mean) >= 1 &
    apply(TPM[, siGM, drop = FALSE], 1, median) >= 1
]

svGM.exp <- rownames(TPM)[
  apply(TPM[, svGM, drop = FALSE], 1, mean) >= 1 &
    apply(TPM[, svGM, drop = FALSE], 1, median) >= 1
]

svbBM.exp <- rownames(TPM)[
  apply(TPM[, svbBM, drop = FALSE], 1, mean) >= 1 &
    apply(TPM[, svbBM, drop = FALSE], 1, median) >= 1
]

svdBM.exp <- rownames(TPM)[
  apply(TPM[, svdBM, drop = FALSE], 1, mean) >= 1 &
    apply(TPM[, svdBM, drop = FALSE], 1, median) >= 1
]

svco.exp <- rownames(TPM)[
  apply(TPM[, svco, drop = FALSE], 1, mean) >= 1 &
    apply(TPM[, svco, drop = FALSE], 1, median) >= 1
]

expressed.Mg <- unique(c(
  siGM.exp,
  svGM.exp,
  svbBM.exp,
  svdBM.exp,
  svco.exp
))

length(expressed.Mg)

rm(siGM.exp, svGM.exp, svbBM.exp, svdBM.exp, svco.exp)


# ==============================================================================
# 5. Principal component analysis
# ==============================================================================

sample_order <- c(siGM, svGM, svbBM, svdBM, svco)

pca_matrix <- t(
  TPM[
    expressed.Mg,
    sample_order,
    drop = FALSE
  ]
)

sample_metadata <- data.frame(
  sample = factor(
    sample[sample_order],
    levels = c("siGM", "svGM", "svbBM", "svdBM", "svco")
  ),
  plant = factor(plant[sample_order])
)

colors <- c(
  "#D55E00", "#009E73", "#E69F00", "#0072B2", "#56B4E9",
  "#CC79A7", "#999999", "#000000", "#F8766D", "#00BFC4"
)

pca_result <- prcomp(
  pca_matrix,
  scale. = TRUE
)

p_pca <- autoplot(
  pca_result,
  data = sample_metadata,
  colour = "sample",
  shape = "plant",
  size = 5,
  alpha = 0.7
) +
  scale_color_manual(values = colors) +
  theme_bw(base_family = "sans")

p_pca


# ==============================================================================
# 6. Hierarchical clustering
# ==============================================================================

cluster_matrix <- t(
  log2(
    TPM[
      expressed.Mg,
      sample_order,
      drop = FALSE
    ] + 1
  )
)

rownames(cluster_matrix) <- paste0(
  sample[sample_order],
  plant[sample_order]
)

sample_clustering <- hclust(
  dist(cluster_matrix),
  method = "ward.D2"
)

plot(sample_clustering)


