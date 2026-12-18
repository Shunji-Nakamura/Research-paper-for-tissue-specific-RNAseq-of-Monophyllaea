# ==============================================================================
# Script: 05_vGM_rGM_DEG_and_Volcano.R
# Purpose: Perform differential expression analysis between reproductive and
#          vegetative groove meristems and generate the volcano plot used in
#          the manuscript
# Author: Shunji Nakamura et al.
#
# Note on sample names:
# This script retains the original sample names used during the analysis.
# These names differ from the terminology used in the manuscript:
#
#   siGM = rGM   (reproductive-phase groove meristem)
#   svGM = vGM   (vegetative-phase groove meristem)
#
# Thus, the siGM vs svGM comparison in this script corresponds to the
# rGM vs vGM comparison described in the manuscript.
#
# Positive m.value indicates higher expression in siGM (= rGM), whereas
# negative m.value indicates higher expression in svGM (= vGM).
# ==============================================================================


# ==============================================================================
# 1. Load required packages
# ==============================================================================

suppressPackageStartupMessages({
  library(TCC)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})


# ==============================================================================
# 2. Load raw count data
# ==============================================================================

load("data/rc.RData")


# ==============================================================================
# 3. Function for calculating A and M values
# ==============================================================================

# This function was present in the original analysis script.
# m.value is calculated as:
# mean(log2(siGM normalized counts)) - mean(log2(svGM normalized counts))

ma_culc <- function(x, n, m) {
  
  x[x < 1] <- 1
  x <- log2(x)
  
  mean1 <- apply(
    x[, 1:n],
    1,
    mean
  )
  
  mean2 <- apply(
    x[, (n + 1):(n + m)],
    1,
    mean
  )
  
  return(
    list(
      a.value = (mean1 + mean2) / 2,
      m.value = mean1 - mean2
    )
  )
}


# ==============================================================================
# 4. Differential expression analysis: siGM vs svGM
# ==============================================================================

param_FDR <- 0.1

data_siGMsvGM <- rc$rawcount[
  expressed.Mg,
  c(
    siGM,
    svGM,
    svbBM,
    svdBM,
    svco
  )
]

cl_siGMsvGM <- c(
  rep("A_iGM", 3),
  rep("B_vGM", 3),
  rep("C_vbBM", 3),
  rep("D_vdBM", 3),
  rep("E_mic", 3)
)

design_siGMsvGM <- model.matrix(
  ~ cl_siGMsvGM
)

tcc_siGMsvGM <- new(
  "TCC",
  data_siGMsvGM,
  cl_siGMsvGM
)

tcc_siGMsvGM <- calcNormFactors(
  tcc_siGMsvGM,
  norm.method = "tmm",
  test.method = "edger",
  iteration = 3,
  FDR = param_FDR,
  floorPDEG = 0.05,
  design = design_siGMsvGM,
  coef = 2
)

tcc_siGMsvGM.de <- estimateDE(
  tcc_siGMsvGM,
  test.method = "edger",
  FDR = param_FDR,
  design = design_siGMsvGM,
  coef = 2
)

result_siGMsvGM <- getResult(
  tcc_siGMsvGM.de,
  sort = FALSE
)

sum(
  tcc_siGMsvGM.de$stat$q.value < param_FDR
)

x_siGMsvGM <- getNormalizedData(
  tcc_siGMsvGM.de
)

siGMsvGM_result <- cbind(
  x_siGMsvGM[, 1:6],
  getResult(
    tcc_siGMsvGM.de,
    sort = FALSE
  )
)

siGMsvGM_result[, c(8, 9)] <- ma_culc(
  siGMsvGM_result[, 1:6],
  3,
  3
)

head(siGMsvGM_result)


# ==============================================================================
# 5. Save differential-expression results
# ==============================================================================

write.table(
  siGMsvGM_result,
  file = "siGMsvGM_result.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ==============================================================================
# 6. Load genes to label in the volcano plot
# ==============================================================================

de <- siGMsvGM_result

deTa <- read.csv(
  "data/Label_for_volcanoplot_iGM_vs_vGM.csv",
  header = TRUE,
  check.names = FALSE
)

deTa_label <- de %>%
  inner_join(
    deTa,
    by = "gene_id"
  )


# ==============================================================================
# 7. Define thresholds and classify genes
# ==============================================================================

fc_cutoff <- 1
p_cutoff <- 0.1

de$diffexpressed <- "ns"

de$diffexpressed[
  de$m.value >= fc_cutoff &
    de$q.value < p_cutoff
] <- "up"

de$diffexpressed[
  de$m.value <= -fc_cutoff &
    de$q.value < p_cutoff
] <- "down"

de$diffexpressed <- factor(
  de$diffexpressed,
  levels = c(
    "up",
    "down",
    "ns"
  )
)

# Re-create the label data after assigning the expression categories.
deTa_label <- de %>%
  inner_join(
    deTa,
    by = "gene_id"
  )


# ==============================================================================
# 8. Define plot appearance
# ==============================================================================

cols_fill <- c(
  "up" = "#F6C177",
  "down" = "#EB6F92",
  "ns" = "gray85"
)

cols_col <- c(
  "up" = "transparent",
  "down" = "transparent",
  "ns" = "transparent"
)

sizes <- c(
  "up" = 2,
  "down" = 2,
  "ns" = 2
)

alphas <- c(
  "up" = 0.9,
  "down" = 0.9,
  "ns" = 0.9
)

x_lim <- 12

y_max <- max(
  -log10(de$q.value),
  na.rm = TRUE
) * 1.1


# ==============================================================================
# 9. Generate volcano plot
# ==============================================================================

g <- ggplot(
  data = de,
  aes(
    x = m.value,
    y = -log10(q.value)
  )
) +
  
  geom_vline(
    xintercept = c(
      -fc_cutoff,
      fc_cutoff
    ),
    col = "grey60",
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  geom_hline(
    yintercept = -log10(p_cutoff),
    col = "grey60",
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  geom_point(
    aes(
      fill = diffexpressed,
      color = diffexpressed,
      size = diffexpressed,
      alpha = diffexpressed
    ),
    shape = 21,
    stroke = 0.1
  ) +
  
  geom_point(
    data = deTa_label,
    aes(
      fill = diffexpressed
    ),
    shape = 21,
    color = "black",
    size = 2,
    stroke = 0.5,
    alpha = 1
  ) +
  
  geom_text_repel(
    data = deTa_label,
    aes(
      label = Symbol
    ),
    size = 4,
    fontface = "italic",
    box.padding = 0.6,
    point.padding = 0.5,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.color = "black",
    segment.size = 0.4
  ) +
  
  scale_fill_manual(
    values = cols_fill
  ) +
  
  scale_color_manual(
    values = cols_col
  ) +
  
  scale_size_manual(
    values = sizes
  ) +
  
  scale_alpha_manual(
    values = alphas
  ) +
  
  scale_x_continuous(
    breaks = seq(
      -x_lim,
      x_lim,
      4
    ),
    limits = c(
      -x_lim,
      x_lim
    )
  ) +
  
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(
      0,
      y_max
    )
  ) +
  
  labs(
    x = expression(log[2]~FC),
    y = expression(-log[10]~FDR)
  ) +
  
  theme_classic(
    base_size = 10,
    base_family = "sans"
  ) +
  
  theme(
    legend.position = "none",
    axis.line = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    axis.text = element_text(
      color = "black",
      size = 8
    ),
    axis.title = element_text(
      color = "black",
      size = 10,
      face = "bold"
    )
  )

print(g)


# ==============================================================================
# 10. Save volcano plot
# ==============================================================================

ggsave(
  filename = "Bulk_iGM_vs_vGM_volcano_plot.pdf",
  plot = g,
  width = 4,
  height = 4,
  dpi = 300
)