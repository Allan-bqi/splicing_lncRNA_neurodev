#devtools::install_github("iza-mcac/MetaVolcanoR")
#remotes::install_github("luciorq/isoformic")
#BiocManager::install("fishpond")
#BiocManager::install("tximport")
#BiocManager::install("tximeta")
#BiocManager::install("DESeq2")
#install.packages("remotes")
#install.packages("BiocManager")

library(isoformic)
library(tidyverse)
library(tximport)
library(stringr)
library(fs)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(DESeq2)
library(tximeta)
library(fishpond)
library(cowplot)
library(tibble)
library(SummarizedExperiment)
library(S4Vectors)
library(edgeR)
library(splines)
#library(MetaVolcanoR)


# 1. Upload data ---------------------------------------------------------------
# Reading raw counts
GSE217469_counts <- readr::read_csv("/data/mendel/allanca/neurodev_proj/GSE217469/counts_full.csv")
GSE303838_counts <- readr::read_csv("/data/mendel/allanca/neurodev_proj/GSE303838/counts_full.csv")


# 2. EdgeR for both ------------------------------------------------------------
# Analyze GSE217469
raw_counts <- GSE217469_counts

# Create metadata
metadata <- data.frame(
  names = colnames(raw_counts)[-1]
)

# Extract time point
metadata$cell_type <- sub("_.*", "", metadata$names)

# Extract cell line
metadata$cell_line <- sub("^[^_]+_([^_]+)_.*", "\\1", metadata$names)

# Match metadata to count matrix
metadata <- metadata[
  match(colnames(raw_counts)[-1], metadata$names),
]

# Check sample order
stopifnot(all(metadata$names == colnames(raw_counts)[-1]))

# Create numeric differentiation day
metadata$day_num <- c(
  D0 = 0,
  D06 = 6,
  D21 = 21
)[metadata$cell_type]

# Convert cell line to factor
metadata$cell_line <- factor(metadata$cell_line)

# Create count matrix
counts <- as.matrix(raw_counts[, -1])

# Assign transcript names
rownames(counts) <- raw_counts[[1]]

# Convert to integer
storage.mode(counts) <- "integer"

# Create DGEList
dge <- edgeR::DGEList(counts = counts)

# Build design matrix
design <- model.matrix(
  ~ day_num,
  data = metadata
)

# Filter lowly expressed transcripts
keep <- edgeR::filterByExpr(
  y = dge,
  design = design
)

# Keep expressed transcripts
dge <- dge[
  keep,
  ,
  keep.lib.sizes = FALSE
]

# Calculate normalization factors
dge <- edgeR::calcNormFactors(dge)

# Estimate dispersions
dge <- edgeR::estimateDisp(
  y = dge,
  design = design
)

# Fit quasi-likelihood GLM
fit <- edgeR::glmQLFit(
  y = dge,
  design = design
)

# Test trajectory effect
qlf <- edgeR::glmQLFTest(
  fit,
  coef = "day_num"
)

# Extract results
de_results_217469 <- edgeR::topTags(
  qlf,
  n = Inf,
  sort.by = "PValue"
)$table

# Add transcript names
de_results_217469 <- tibble::rownames_to_column(
  de_results_217469,
  "transcript_name"
)

# Rename logFC
de_results_217469 <- dplyr::rename(
  de_results_217469,
  logFC_per_day = logFC
)

# Estimate D21 vs D0 logFC
de_results_217469 <- dplyr::mutate(
  de_results_217469,
  logFC_D21_vs_D0 = logFC_per_day * 21
)

# Order by significance
de_results_217469 <- dplyr::arrange(
  de_results_217469,
  FDR
)

# Keep significant transcripts
de_sig_217469 <- dplyr::filter(
  de_results_217469,
  FDR < 0.05
)

# Analyze GSE303838
raw_counts <- GSE303838_counts

# Create metadata
metadata <- data.frame(
  names = colnames(raw_counts)[-1]
)

# Extract time point
metadata$cell_type <- sub("_.*", "", metadata$names)

# Extract cell line
metadata$cell_line <- sub("^[^_]+_([^_]+)_.*", "\\1", metadata$names)

# Match metadata to count matrix
metadata <- metadata[
  match(colnames(raw_counts)[-1], metadata$names),
]

# Check sample order
stopifnot(all(metadata$names == colnames(raw_counts)[-1]))

# Create numeric differentiation day
metadata$day_num <- c(
  D0 = 0,
  D03 = 3,
  D07 = 7,
  D21 = 21
)[metadata$cell_type]

# Convert cell line to factor
metadata$cell_line <- factor(metadata$cell_line)

# Create count matrix
counts <- as.matrix(raw_counts[, -1])

# Assign transcript names
rownames(counts) <- raw_counts[[1]]

# Convert to integer
storage.mode(counts) <- "integer"

# Create DGEList
dge <- edgeR::DGEList(counts = counts)

# Build design matrix
design <- model.matrix(
  ~ day_num,
  data = metadata
)

# Filter lowly expressed transcripts
keep <- edgeR::filterByExpr(
  y = dge,
  design = design
)

# Keep expressed transcripts
dge <- dge[
  keep,
  ,
  keep.lib.sizes = FALSE
]

# Calculate normalization factors
dge <- edgeR::calcNormFactors(dge)

# Estimate dispersions
dge <- edgeR::estimateDisp(
  y = dge,
  design = design
)

# Fit quasi-likelihood GLM
fit <- edgeR::glmQLFit(
  y = dge,
  design = design
)

# Test trajectory effect
qlf <- edgeR::glmQLFTest(
  fit,
  coef = "day_num"
)

# Extract results
de_results_303838 <- edgeR::topTags(
  qlf,
  n = Inf,
  sort.by = "PValue"
)$table

# Add transcript names
de_results_303838 <- tibble::rownames_to_column(
  de_results_303838,
  "transcript_name"
)

# Rename logFC
de_results_303838 <- dplyr::rename(
  de_results_303838,
  logFC_per_day = logFC
)

# Estimate D21 vs D0 logFC
de_results_303838 <- dplyr::mutate(
  de_results_303838,
  logFC_D21_vs_D0 = logFC_per_day * 21
)

# Order by significance
de_results_303838 <- dplyr::arrange(
  de_results_303838,
  FDR
)

# Keep significant transcripts
de_sig_303838 <- dplyr::filter(
  de_results_303838,
  FDR < 0.05
)

# Save
write.csv(de_results_217469, "/data/mendel/allanca/neurodev_proj/GSE217469/DET_edgeR_full.csv")
write.csv(de_results_303838, "/data/mendel/allanca/neurodev_proj/GSE303838/DET_edgeR_full.csv")


# 3. Validation analysis -------------------------------------------------------
# Read edgeR dataframes
GSE249035_DET <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_edgeR_full.csv"
)

GSE217469_DET <- readr::read_csv(
  "/data/mendel/allanca/neurodev_proj/GSE217469/DET_edgeR_full.csv"
)

GSE303838_DET <- readr::read_csv(
  "/data/mendel/allanca/neurodev_proj/GSE303838/DET_edgeR_full.csv"
)

# Put DET dataframes in a named list
DET_list <- list(
  GSE249035 = GSE249035_DET,
  GSE217469 = GSE217469_DET,
  GSE303838 = GSE303838_DET
)

# Bind rows and add accession
DET_full <- purrr::map2_dfr(
  DET_list,
  names(DET_list),
  ~ .x |>
    dplyr::mutate(accession = .y, .before = 1)
)

# Removing cols
DET_full <- DET_full %>%
  dplyr::select(-c(2, 9, 10))

# Save
write.csv(DET_full, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_transcript_validation.csv",
          row.names = F)

# Filter significant DETs
GSE249035_sig <- GSE249035_DET %>%
  dplyr::filter(FDR < 0.05) %>%
  dplyr::rename(logFC = logFC_per_day) %>%
  dplyr::select(transcript_name, logFC)

GSE217469_sig <- GSE217469_DET %>%
  dplyr::filter(FDR < 0.05) %>%
  dplyr::rename(logFC = logFC_per_day) %>%
  dplyr::select(transcript_name, logFC)

GSE303838_sig <- GSE303838_DET %>%
  dplyr::filter(FDR < 0.05) %>%
  dplyr::rename(logFC = logFC_per_day) %>%
  dplyr::select(transcript_name, logFC)

# GSE217469 vs GSE249035
comp_217469 <- dplyr::inner_join(
  GSE249035_sig,
  GSE217469_sig,
  by = "transcript_name",
  suffix = c("_main", "_val")
)

# Number of significant DETs
n_main <- nrow(GSE249035_sig)
n_217469 <- nrow(GSE217469_sig)

# Number of shared significant DETs
n_shared_217469 <- nrow(comp_217469)

# % of PRIMARY dataset present in validation dataset
overlap_main_217469 <- n_shared_217469 / n_main

# % of VALIDATION dataset present in primary dataset
overlap_val_217469 <- n_shared_217469 / n_217469

# Concordance among shared DETs
concordance_217469 <- mean(
  sign(comp_217469$logFC_main) ==
    sign(comp_217469$logFC_val),
  na.rm = TRUE
)

# GSE303838 vs GSE249035
comp_303838 <- dplyr::inner_join(
  GSE249035_sig,
  GSE303838_sig,
  by = "transcript_name",
  suffix = c("_main", "_val")
)

# Number of significant DETs
n_303838 <- nrow(GSE303838_sig)

# Number of shared significant DETs
n_shared_303838 <- nrow(comp_303838)

# % of PRIMARY dataset present in validation dataset
overlap_main_303838 <- n_shared_303838 / n_main

# % of VALIDATION dataset present in primary dataset
overlap_val_303838 <- n_shared_303838 / n_303838

# Concordance among shared DETs
concordance_303838 <- mean(
  sign(comp_303838$logFC_main) ==
    sign(comp_303838$logFC_val),
  na.rm = TRUE
)

# Print exact values
cat(
  "\nGSE217469:\n",
  "Primary DETs:", n_main, "\n",
  "Validation DETs:", n_217469, "\n",
  "Shared DETs:", n_shared_217469, "\n",
  "Primary → Validation overlap:",
  round(overlap_main_217469 * 100, 2), "%\n",
  "Validation → Primary overlap:",
  round(overlap_val_217469 * 100, 2), "%\n",
  "Concordance:",
  round(concordance_217469 * 100, 2), "%\n"
)

cat(
  "\nGSE303838:\n",
  "Primary DETs:", n_main, "\n",
  "Validation DETs:", n_303838, "\n",
  "Shared DETs:", n_shared_303838, "\n",
  "Primary → Validation overlap:",
  round(overlap_main_303838 * 100, 2), "%\n",
  "Validation → Primary overlap:",
  round(overlap_val_303838 * 100, 2), "%\n",
  "Concordance:",
  round(concordance_303838 * 100, 2), "%\n"
)

# Data frame for plotting
plot_df <- tibble::tibble(
  
  dataset = c(
    "GSE217469",
    "GSE217469",
    "GSE217469",
    "GSE303838",
    "GSE303838",
    "GSE303838"
  ),
  
  metric = c(
    "Primary overlap",
    "Validation overlap",
    "Concordance",
    "Primary overlap",
    "Validation overlap",
    "Concordance"
  ),
  
  proportion = c(
    overlap_main_217469,
    overlap_val_217469,
    concordance_217469,
    overlap_main_303838,
    overlap_val_303838,
    concordance_303838
  )
) %>%
  dplyr::mutate(
    
    # Explicit order of bars
    metric = factor(
      metric,
      levels = c(
        "Primary overlap",
        "Validation overlap",
        "Concordance"
      )
    ),
    
    percentage = proportion * 100,
    
    label = paste0(
      formatC(
        percentage,
        format = "f",
        digits = 2
      ),
      "%"
    )
  )


# Plot
p <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x = dataset,
    y = proportion,
    fill = metric
  )
) +
  
  ggplot2::geom_col(
    position = ggplot2::position_dodge(width = 0.65),
    width = 0.5,
    color = "black",
    linewidth = 0.3
  ) +
  
  # Exact percentage labels
  ggplot2::geom_text(
    ggplot2::aes(
      label = label
    ),
    position = ggplot2::position_dodge(width = 0.65),
    vjust = -0.4,
    size = 3
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(0, 1.10),
    labels = scales::percent_format(
      accuracy = 1
    ),
    expand = ggplot2::expansion(
      mult = c(0, 0.02)
    )
  ) +
  
  ggplot2::scale_fill_manual(
    values = c(
      "Primary overlap" = "#4C78A8",
      "Validation overlap" = "#99DDC8",
      "Concordance" = "#F58518"
    )
  ) +
  
  ggplot2::labs(
    x = NULL,
    y = "Percentage",
    fill = NULL
  ) +
  
  ggplot2::theme_classic(
    base_size = 12
  ) +
  
  ggplot2::theme(
    legend.position = "right",
    axis.text.x = ggplot2::element_text(
      face = "bold"
    )
  )


# Visualize
p

# Save
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/valid_bars.pdf",
  plot = p,
  width = 5,
  height = 2.7
)

# Join main dataset with GSE217469
corr_217469 <- inner_join(
  GSE249035_sig,
  GSE217469_sig,
  by = "transcript_name",
  suffix = c("_main", "_217469")
)

# Join main dataset with GSE303838
corr_303838 <- inner_join(
  GSE249035_sig,
  GSE303838_sig,
  by = "transcript_name",
  suffix = c("_main", "_303838")
)

# Pearson correlations
cor_217469 <- cor.test(
  corr_217469$logFC_main,
  corr_217469$logFC_217469,
  method = "pearson"
)

cor_303838 <- cor.test(
  corr_303838$logFC_main,
  corr_303838$logFC_303838,
  method = "pearson"
)

# Plot: Main vs GSE217469
p1 <- ggplot(
  corr_217469,
  aes(
    x = logFC_main,
    y = logFC_217469
  )
) +
  
  ggrastr::geom_point_rast(
    size = 2.2,
    alpha = 0.7,
    color = "#BEE9E8",
    raster.dpi = 100
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 0.8
  ) +
  
  ggpubr::stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  labs(
    x = "Main dataset logFC",
    y = "GSE217469 logFC"
  ) +
  
  theme_classic(base_size = 12)

# Plot: Main vs GSE303838
p2 <- ggplot(
  corr_303838,
  aes(
    x = logFC_main,
    y = logFC_303838
  )
) +
  
  ggrastr::geom_point_rast(
    size = 2.2,
    alpha = 0.7,
    color = "#BEE9E8",
    raster.dpi = 100
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 0.8
  ) +
  
  ggpubr::stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  labs(
    x = "Main dataset logFC",
    y = "GSE303838 logFC"
  ) +
  
  theme_classic(base_size = 12)

# Display
p1
p2

# Combine plots
p_panel <- p1 + p2 +
  patchwork::plot_layout(ncol = 2)

# Display
p_panel

# Save
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/valid_correlation.pdf",
  plot = p_panel,
  width = 5,
  height = 2.5
)

