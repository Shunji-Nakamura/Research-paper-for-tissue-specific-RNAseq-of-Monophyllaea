# Tissue-Specific Bulk RNA-seq Analysis of Monophyllaea glabra

> **Rewired meristem regulation drives morphological evolution of the one-leaf developmental system in *Monophyllaea glabra***  
> Shunji Nakamura et al.  
> *bioRxiv*, 2026. [🔗 Read the preprint](https://www.biorxiv.org/content/10.64898/2026.08.05.742951v1)

## Overview
This repository contains the R script pipeline for tissue-specific bulk RNA-seq analysis of *Monophyllaea glabra*. The workflow includes expression filtering and sample-level comparison, TCC/edgeR-based normalization and differential expression analysis, baySeq-based identification of tissue-associated expression patterns, and visualization of GM-associated genes.

The original sample names used in the analysis scripts are retained for reproducibility. `siGM`, `svGM`, `svbBM`, `svdBM`, and `svco` correspond to `rGM`, `vGM`, `vbBM`, `vdBM`, and `vMIC`, respectively, in the manuscript.

**Authors:** Shunji Nakamura et al.

## Prerequisites
This pipeline was developed using R. Ensure the following packages are installed:

* `TCC`
* `baySeq`
* `edgeR`
* `dplyr`
* `tidyr`
* `ggplot2`
* `ggfortify`
* `ggrepel`
* `ComplexHeatmap`
* `circlize`
* `ggsci`

## Directory Structure
Please organize your working directory as follows before running the scripts:

```text
project_root/
├── data/
│   ├── TPM.txt
│   ├── rc.RData
│   ├── Lists_ForLabel_GM_forHeatmap.csv
│   └── Label_for_volcanoplot_iGM_vs_vGM.csv
├── results/
│   ├── bayseq_values.txt
│   └── siGMsvGM_result.txt
├── scripts/
│   ├── 01_Data_Preparation_and_QC.R
│   ├── 02_TCC_Normalization.R
│   ├── 03_baySeq_Tissue_Specific_Expression.R
│   ├── 04_GM_Expression_Heatmap.R
│   └── 05_vGM_rGM_DEG_and_Volcano.R
└── README.md
```

## Pipeline Scripts

* **`01_Data_Preparation_and_QC.R`**
  * **Purpose:** Filters expressed genes and performs principal component analysis and hierarchical clustering across the five tissue types.

* **`02_TCC_Normalization.R`**
  * **Purpose:** Performs low-count filtering, TMM normalization, and differential expression analysis using TCC/edgeR.

* **`03_baySeq_Tissue_Specific_Expression.R`**
  * **Purpose:** Identifies tissue-associated expression patterns using baySeq.
  * **Key Output:** `bayseq_values.txt`.

* **`04_GM_Expression_Heatmap.R`**
  * **Purpose:** Selects GM-associated genes and generates the expression heatmap shown in **Fig. 2B**.

* **`05_vGM_rGM_DEG_and_Volcano.R`**
  * **Purpose:** Performs differential expression analysis between vegetative and reproductive GMs and generates the volcano plot shown in **Fig. 2G**.
  * **Key Output:** `siGMsvGM_result.txt`.

## Usage
It is recommended to run the scripts sequentially from your R console or RStudio to ensure data dependencies are met.

```R
source("scripts/01_Data_Preparation_and_QC.R")
source("scripts/02_TCC_Normalization.R")
source("scripts/03_baySeq_Tissue_Specific_Expression.R")
source("scripts/04_GM_Expression_Heatmap.R")
source("scripts/05_vGM_rGM_DEG_and_Volcano.R")
```

The bulk RNA-seq raw sequencing data are available from DDBJ under BioProject accession **PRJDB42067**.

## Citation
If you utilize this pipeline or the associated code in your research, please cite:

> Nakamura et al. (2026). **Rewired meristem regulation drives morphological evolution of the one-leaf developmental system in *Monophyllaea glabra*.** *bioRxiv*. DOI: 10.64898/2026.08.05.742951v1