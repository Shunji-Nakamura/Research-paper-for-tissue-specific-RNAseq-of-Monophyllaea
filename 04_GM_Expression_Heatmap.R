# ==============================================================================
# Script: 04_GM_Expression_Heatmap.R
# Purpose: Select GM-associated genes and visualize their expression patterns
#          across tissues using a gene-wise Z-score heatmap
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
# In the processed expression matrix, these tissues are referred to as:
#
#   iGM  = rGM
#   vGM  = vGM
#   vbBM = vbBM
#   vdBM = vdBM
#   mic  = vMIC
#
# This script assumes that 02_TCC_Normalization.R and
# 03_baySeq_Tissue_Specific_Expression.R have already been run and that
# norm_count.Mg and tmp are available.
# ==============================================================================


# ==============================================================================
# 1. Load required packages
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ComplexHeatmap)
  library(circlize)
  library(ggsci)
})


# ==============================================================================
# 2. Select GM-associated genes
# ==============================================================================

gen <- as.data.frame(tmp) %>%
  dplyr::filter(orderings == "GM>other") %>%
  dplyr::filter(q.value < 0.05) %>%
  dplyr::filter(GM > 0.6) %>%
  dplyr::select(gene) %>%
  unlist()

dat <- norm_count.Mg[gen, ]


# ==============================================================================
# 3. Calculate mean expression across biological replicates
# ==============================================================================

mat <- as.data.frame(dat) %>%
  rownames_to_column("gene") %>%
  gather(key = sample, value = NC, -gene) %>%
  mutate(
    sample_group = case_when(
      grepl("^siGM", sample) ~ "iGM",
      grepl("^svGM", sample) ~ "vGM",
      grepl("^svbBM", sample) ~ "vbBM",
      grepl("^svdBM", sample) ~ "vdBM",
      grepl("^svco", sample) ~ "mic"
    )
  ) %>%
  group_by(gene, sample_group) %>%
  summarize(
    NC = mean(NC),
    .groups = "keep"
  ) %>%
  spread(
    key = sample_group,
    value = NC
  )

mat <- as.data.frame(mat)
rownames(mat) <- mat$gene
mat <- mat[, -1]

mat <- log2(mat + 1)

mat <- mat[
  ,
  c("iGM", "vGM", "vbBM", "vdBM", "mic")
]

mat <- as.matrix(mat)


# ==============================================================================
# 4. Calculate gene-wise Z-scores
# ==============================================================================

zs <- t(
  scale(
    t(mat)
  )
)


# ==============================================================================
# 5. Order genes by GM posterior probability
# ==============================================================================

o <- order(
  tmp$GM,
  decreasing = TRUE,
  na.last = TRUE
)

gene_order <- tmp$gene[o]

gene_order_in_mat <- gene_order[
  gene_order %in% rownames(zs)
]

gene_order_in_mat <- gene_order_in_mat[
  !duplicated(gene_order_in_mat)
]

mat_reordered <- zs[
  gene_order_in_mat,
  ,
  drop = FALSE
]


# ==============================================================================
# 6. Define genes to label
# ==============================================================================

rows_label <- read.csv(
  "data/Lists_ForLabel_GM_forHeatmap.csv"
)

rows_to_label <- rows_label$gene

idx <- match(
  rows_to_label,
  rownames(mat_reordered)
)


# ==============================================================================
# 7. Generate heatmap
# ==============================================================================

cols <- pal_material("amber")(10)

breaks <- seq(
  -1.5,
  1.5,
  length.out = length(cols) + 1
)

values <- breaks[-1]

col_fun <- colorRamp2(
  values,
  cols
)

ht <- Heatmap(
  mat_reordered,
  name = "Expression",
  col = col_fun,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_row_names = TRUE,
  row_title = NULL,
  column_title = NULL,
  heatmap_legend_param = list(
    title = "Expression level",
    legend_direction = "horizontal",
    at = c(-1.5, 0, 1.5),
    labels = c("-1.5", "0", "1.5"),
    title_position = "topcenter",
    legend_width = unit(4, "cm"),
    title_gp = gpar(
      fontsize = 10,
      fontface = "bold"
    ),
    labels_gp = gpar(
      fontsize = 9
    )
  )
)


# ==============================================================================
# 8. Add labels for selected genes
# ==============================================================================

ha_right <- rowAnnotation(
  mark = anno_mark(
    at = idx,
    labels = rows_to_label,
    which = "row",
    side = "right",
    labels_gp = gpar(
      fontsize = 8,
      col = "black"
    ),
    link_gp = gpar(
      lwd = 0.8,
      col = "grey50"
    ),
    padding = unit(1.5, "mm"),
    extend = unit(c(0, 4), "mm")
  )
)


# ==============================================================================
# 9. Save heatmap
# ==============================================================================

pdf(
  "heatmap_right_labels_GMdesc.pdf",
  width = 6,
  height = 8
)

draw(
  ht + ha_right,
  heatmap_legend_side = "top",
  merge_legend = TRUE,
  padding = unit(c(10, 40, 5, 5), "mm")
)

dev.off()