#remotes::install_github("luciorq/isoformic")
#BiocManager::install("fishpond")
#BiocManager::install("tximport")
#BiocManager::install("tximeta")
#BiocManager::install("DESeq2")
#install.packages("remotes")
#install.packages("BiocManager")
#install.packages("ggridges")
#install.packages("effsize")
#install.packages('coin')
#install.packages("ggrastr")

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
library(ComplexHeatmap)
library(grid)
library(circlize)
library(ggrepel)
library(purrr)
library(GenomicFeatures)
library(txdbmaker)
library(ggridges)
library(ggpubr)
library(effsize)
library(ggrastr)


# 1. Upload data ---------------------------------------------------------------
# Reading differential expression dfs
DEG_all <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_full.csv")
DET_all <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Filtering
DEG_filtered <- DEG_all %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(!comparison %in% c("D0_D37", "D0_D09"))
DEG_filtered <- DEG_filtered[, -1]


DET_filtered <- DET_all %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(!comparison %in% c("D0_D37", "D0_D09"))

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Uploading TxDb
TxDbv48 <- txdbmaker::makeTxDbFromGFF(
  "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz",
  format = "gtf"
)

# Removing rows
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 7)

# Merging
DET_filtered <- dplyr::left_join(
  DET_filtered,
  txtogene_small,
  by = "transcript_name"
)

# Extract exons grouped by transcript
exons_by_tx <- exonsBy(
  TxDbv48,
  by = "tx",
  use.names = TRUE
)


# 2. Adjusting gene_biotype ----------------------------------------------------
# Removing cols
txtogene_vh48_filtered <- txtogene_vh48 %>%
  dplyr::select(6, 8) %>%
  distinct()

# Removing duplicates
txtogene_vh48_single_type <- txtogene_vh48_filtered %>%
  dplyr::group_by(gene_name) %>%
  dplyr::summarise(
    transcript_type = dplyr::case_when(
      any(transcript_type == "protein_coding") ~ "protein_coding",
      any(transcript_type == "lncRNA") ~ "lncRNA",
      TRUE ~ dplyr::first(transcript_type)
    ),
    .groups = "drop"
  )

# Checking
txtogene_vh48_single_type %>%
  dplyr::count(gene_name) %>%
  dplyr::filter(n > 1)

# Merging
DEG_filtered <- dplyr::left_join(
  DEG_filtered,
  txtogene_vh48_single_type,
  by = "gene_name"
)


# 3. Gene x transcript ---------------------------------------------------------
# define function to prepare DEG/DET data
prepare_DE_long <- function(df, feature_type) {
  
  # filter relevant rows and create abs log2FC
  df <- df %>%
    dplyr::filter(
      transcript_type %in% c("protein_coding", "lncRNA"),
      comparison %in% c("D0_D04", "D04_D09", "D09_D37")
    ) %>%
    dplyr::mutate(
      feature = feature_type,
      log2FC_abs = base::abs(log2FC)
    )
  
  # add transcript_name column if missing (for DEG)
  if (!"transcript_name" %in% base::colnames(df)) {
    df <- df %>%
      dplyr::mutate(transcript_name = NA_character_)
  }
  
  # select relevant columns
  df %>%
    dplyr::select(
      comparison,
      transcript_type,
      feature,
      log2FC_abs
    )
}

# prepare DEG data
deg_long <- prepare_DE_long(DEG_filtered, "DEG")

# prepare DET data
det_long <- prepare_DE_long(DET_filtered, "DET")

# combine DEG and DET
combined_DE <- dplyr::bind_rows(deg_long, det_long)

# set factor order for comparison
combined_DE$comparison <- base::factor(
  combined_DE$comparison,
  levels = c("D0_D04", "D04_D09", "D09_D37")
)

# set factor order for transcript type
combined_DE$transcript_type <- base::factor(
  combined_DE$transcript_type,
  levels = c("lncRNA", "protein_coding")
)

# define bin width
bin_width <- 0.1

# compute maximum log2FC
max_fc <- base::ceiling(base::max(combined_DE$log2FC_abs, na.rm = TRUE))

# assign bins
binned <- combined_DE %>%
  dplyr::mutate(
    bin = base::cut(
      log2FC_abs,
      breaks = base::seq(0, max_fc, by = bin_width),
      include.lowest = TRUE,
      right = FALSE
    )
  )

# count features per bin
bin_counts <- binned %>%
  dplyr::count(
    comparison,
    transcript_type,
    feature,
    bin,
    name = "n"
  ) %>%
  tidyr::pivot_wider(
    names_from = feature,
    values_from = n,
    values_fill = 0
  ) %>%
  dplyr::mutate(
    delta = DET - DEG,
    bin_numeric = base::as.numeric(
      stringr::str_extract(bin, "(?<=,)[0-9.]+")
    )
  )

# compute per-comparison max x where delta > 0
x_limits_df <- bin_counts %>%
  dplyr::filter(delta > 10) %>%
  dplyr::group_by(comparison) %>%
  dplyr::summarise(
    max_x = base::max(bin_numeric, na.rm = TRUE),
    .groups = "drop"
  )

# join limits back
bin_counts <- dplyr::left_join(
  bin_counts,
  x_limits_df,
  by = "comparison"
)

# filter bins within positive delta range
bin_counts_filt <- bin_counts %>%
  dplyr::filter(bin_numeric <= max_x)

# create delta plot
p_delta <- ggplot2::ggplot(
  bin_counts_filt,
  ggplot2::aes(
    x = bin_numeric,
    y = delta
  )
) +
  
  # zero reference
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  
  # bars with border
  ggplot2::geom_col(
    fill = "#394F49",
    alpha = 0.5,
    color = "#2C3A37",
    linewidth = 0.2
  ) +
  
  # overlay line to show shape
  ggplot2::geom_line(
    color = "#1F2A28",
    linewidth = 0.7,
    alpha = 0.7
  ) +
  
  # facet with free x scale
  ggplot2::facet_grid(
    transcript_type ~ comparison,
    scales = "free"
  ) +
  
  # labels
  ggplot2::labs(
    x = "Abs(log2FC)",
    y = expression(Delta~features)
  ) +
  
  # theme
  ggplot2::theme_classic() +
  ggplot2::theme(
    text = ggplot2::element_text(size = 12),
    strip.text = ggplot2::element_text(size = 13, face = "bold")
  )

# print plot
p_delta

# Save figure
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/DE_gene_transcript.pdf",
  plot = p_delta,
  width = 10,
  height = 4
)


# # 4. (UPvsDOWN) tx length ------------------------------------------------------
# # Filtering
# DEG_filtered <- DEG_filtered %>%
#   dplyr::filter(abs(log2FC) > 2)
# 
# 
# DET_filtered <- DET_filtered %>%
#   dplyr::filter(abs(log2FC) > 2)
# 
# # # Removing columns
# # txtogene_small <- txtogene_vh48 %>%
# #   dplyr::select(5, 7)
# # 
# # # Merging
# # DET_filtered <- dplyr::left_join(
# #   DET_filtered,
# #   txtogene_small,
# #   by = "transcript_name")
# 
# # Prepare DET data
# det_tx <- DET_filtered %>%
#   
#   # filter relevant data
#   dplyr::filter(
#     transcript_type %in% c("protein_coding", "lncRNA"),
#     comparison %in% c("D0_D04", "D04_D09", "D09_D37"),
#     !is.na(tx_length),
#     !is.na(log2FC),
#     log2FC != 0
#   ) %>%
#   
#   # create variables
#   dplyr::mutate(
#     tx_length = base::as.numeric(tx_length),
#     regulation = dplyr::if_else(log2FC > 0, "Upregulated", "Downregulated")
#   ) %>%
#   
#   # keep columns
#   dplyr::select(
#     transcript_name,
#     comparison,
#     transcript_type,
#     regulation,
#     tx_length
#   )
# 
# # factor ordering
# det_tx$comparison <- base::factor(
#   det_tx$comparison,
#   levels = c("D0_D04", "D04_D09", "D09_D37")
# )
# 
# det_tx$transcript_type <- base::factor(
#   det_tx$transcript_type,
#   levels = c("lncRNA", "protein_coding")
# )
# 
# det_tx$regulation <- base::factor(
#   det_tx$regulation,
#   levels = c("Upregulated", "Downregulated")
# )
# 
# # compute 90th percentile per transcript type
# x_limits <- det_tx %>%
#   dplyr::group_by(transcript_type) %>%
#   dplyr::summarise(
#     q90 = stats::quantile(tx_length, 0.98, na.rm = TRUE),
#     .groups = "drop"
#   )
# 
# # join limits back to dataset
# det_tx <- det_tx %>%
#   dplyr::left_join(x_limits, by = "transcript_type")
# 
# # filter to keep only values within 90%
# det_tx_filt <- det_tx %>%
#   dplyr::filter(tx_length <= q90)
# 
# # create ridge plot
# p_tx_ridge <- ggplot2::ggplot(
#   det_tx_filt,
#   ggplot2::aes(
#     x = tx_length,
#     y = comparison,
#     fill = transcript_type,
#     color = transcript_type,
#     group = interaction(comparison, transcript_type)
#   )
# ) +
#   
#   # ridge densities
#   ggridges::geom_density_ridges(
#     ggplot2::aes(height = after_stat(density)),
#     stat = "density",
#     alpha = 0.5,
#     scale = 1.2,
#     rel_min_height = 0.01,
#     linewidth = 0.6
#   ) +
#   
#   # facet by regulation
#   ggplot2::facet_wrap(
#     ~ regulation,
#     nrow = 1,
#     scales = "free_x"
#   ) +
#   
#   # colors for transcript types
#   ggplot2::scale_fill_manual(
#     values = c(
#       "protein_coding" = "#04F06A",
#       "lncRNA"         = "#41521F"
#     )
#   ) +
#   
#   ggplot2::scale_color_manual(
#     values = c(
#       "protein_coding" = "#03B550",
#       "lncRNA"         = "#232C11"
#     )
#   ) +
#   
#   # labels
#   ggplot2::labs(
#     x = "Transcript length (bp)",
#     y = "Comparison",
#     fill = "Transcript type",
#     color = "Transcript type"
#   ) +
#   
#   # styling
#   scale_x_continuous(expand = c(0, 0)) +
#   scale_y_discrete(expand = c(0, 0)) +
#   coord_cartesian(clip = "off") +
#   
#   # ridge theme
#   ggridges::theme_ridges(grid = FALSE, center_axis_labels = TRUE) +
#   
#   # styling
#   ggplot2::theme(
#     strip.text = ggplot2::element_text(size = 13, face = "bold"),
#     legend.position = "right",
#     axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
#   )
# 
# # visualize
# p_tx_ridge
# 
# # Saving
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_length_up_down.pdf",
#   plot = p_tx_ridge,
#   width = 6,
#   height = 3
# )
# 
# 
# # 5. Exon number and tx length correlation -------------------------------------
# # # Removing rows
# # txtogene_small <- txtogene_vh48 %>%
# #   dplyr::select(5, 7)
# # 
# # # Merging
# # DET_filtered <- dplyr::left_join(
# #   DET_filtered,
# #   txtogene_small,
# #   by = "transcript_name"
# # )
# # 
# # # Extract exons grouped by transcript
# # exons_by_tx <- exonsBy(
# #   TxDbv48,
# #   by = "tx",
# #   use.names = TRUE
# # )
# 
# # Count number of exons per transcript
# exon_counts <- tibble::tibble(
#   transcript_id = names(exons_by_tx),
#   n_exons = as.integer(base::lengths(exons_by_tx))
# )
# 
# # Merging exon counts
# DET_filtered <- DET_filtered %>%
#   dplyr::left_join(
#     exon_counts,
#     by = "transcript_id"
#   )
# 
# # Prepare data
# det_scatter <- DET_filtered %>%
#   dplyr::filter(
#     transcript_type %in% c("protein_coding", "lncRNA"),
#     comparison %in% c("D0_D04", "D04_D09", "D09_D37"),
#     !is.na(tx_length),
#     !is.na(n_exons),
#     !is.na(log2FC)
#   ) %>%
#   dplyr::mutate(
#     tx_length = base::as.numeric(tx_length),
#     n_exons   = base::as.numeric(n_exons),
#     regulation = dplyr::if_else(log2FC > 0, "Upregulated", "Downregulated")
#   ) %>%
#   dplyr::select(
#     comparison,
#     transcript_type,
#     regulation,
#     tx_length,
#     n_exons
#   )
# 
# # Factor ordering
# det_scatter$comparison <- base::factor(
#   det_scatter$comparison,
#   levels = c("D0_D04", "D04_D09", "D09_D37")
# )
# 
# det_scatter$transcript_type <- base::factor(
#   det_scatter$transcript_type,
#   levels = c("lncRNA", "protein_coding")
# )
# 
# det_scatter$regulation <- base::factor(
#   det_scatter$regulation,
#   levels = c("Upregulated", "Downregulated")
# )
# 
# # Color logic (ONLY transcript_type)
# det_scatter <- det_scatter %>%
#   dplyr::mutate(
#     point_color = dplyr::case_when(
#       transcript_type == "lncRNA" ~ "#41521F",
#       transcript_type == "protein_coding" ~ "#04F06A"
#     )
#   )
# 
# # Darker border color
# det_scatter <- det_scatter %>%
#   dplyr::mutate(
#     point_border = grDevices::adjustcolor(
#       point_color,
#       offset = c(-0.3, -0.3, -0.3, 0)
#     )
#   )
# 
# # Compute Spearman correlation + p-value
# cor_df <- det_scatter %>%
#   dplyr::group_by(comparison, transcript_type, regulation) %>%
#   dplyr::summarise(
#     rho = stats::cor(
#       tx_length,
#       n_exons,
#       method = "spearman",
#       use = "complete.obs"
#     ),
#     p_value = stats::cor.test(
#       tx_length,
#       n_exons,
#       method = "spearman"
#     )$p.value,
#     n = dplyr::n(),
#     .groups = "drop"
#   )
# 
# # Adjust p-values (FDR)
# cor_df <- cor_df %>%
#   dplyr::mutate(
#     p_adj = stats::p.adjust(p_value, method = "BH")
#   )
# 
# # Labels
# cor_labels <- cor_df %>%
#   dplyr::mutate(
#     label = base::paste0(
#       "rho = ", base::round(rho, 3),
#       "\nFDR = ", signif(p_adj, 2)
#     )
#   )
# 
# # Plot
# p_scatter <- ggplot2::ggplot(
#   det_scatter,
#   ggplot2::aes(
#     x = base::log10(tx_length),
#     y = n_exons
#   )
# ) +
#   
#   # Rasterized points
#   ggrastr::geom_point_rast(
#     ggplot2::aes(
#       fill = point_color,
#       color = point_border
#     ),
#     shape = 21,
#     size = 1.8,
#     alpha = 0.6,
#     stroke = 0.4,
#     raster.dpi = 50
#   ) +
#   
#   ggplot2::scale_fill_identity() +
#   ggplot2::scale_color_identity() +
#   
#   # LOESS trend
#   ggplot2::geom_smooth(
#     ggplot2::aes(group = 1),
#     method = "loess",
#     se = FALSE,
#     color = "black",
#     linetype = "dashed",
#     linewidth = 0.6
#   ) +
#   
#   # rho + FDR labels
#   ggplot2::geom_text(
#     data = cor_labels,
#     ggplot2::aes(
#       x = -Inf,
#       y = Inf,
#       label = label
#     ),
#     inherit.aes = FALSE,
#     hjust = -0.05,
#     vjust = 1.2,
#     fontface = "bold",
#     size = 3.5
#   ) +
#   
#   # Facets
#   ggplot2::facet_grid(
#     transcript_type + regulation ~ comparison,
#     scales = "free"
#   ) +
#   
#   # Labels
#   ggplot2::labs(
#     x = "log10(tx length)",
#     y = "# exons"
#   ) +
#   
#   ggplot2::theme_bw(base_size = 12) +
#   ggplot2::theme(
#     strip.text = ggplot2::element_text(size = 14, face = "bold"),
#     panel.grid.minor = ggplot2::element_blank()
#   )
# 
# # Visualize
# p_scatter
# 
# # Save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_corr_exon_length.pdf",
#   plot = p_scatter,
#   width = 9,
#   height = 7
# )
# 
# 
# # 6. Line plot of correlations + statistical comparison ------------------------
# # Add grouping variable
# cor_df <- cor_df %>%
#   dplyr::mutate(
#     group = paste(transcript_type, regulation, sep = "_")
#   )
# 
# # Fisher Z test
# fisher_z_test <- function(r1, r2, n1, n2) {
#   z1 <- 0.5 * log((1 + r1) / (1 - r1))
#   z2 <- 0.5 * log((1 + r2) / (1 - r2))
#   se <- sqrt(1/(n1 - 3) + 1/(n2 - 3))
#   z  <- (z1 - z2) / se
#   p  <- 2 * (1 - stats::pnorm(abs(z)))
#   return(p)
# }
# 
# # Compare lncRNA vs protein_coding WITHIN each regulation
# test_biotype <- cor_df %>%
#   dplyr::select(comparison, regulation, transcript_type, rho, n) %>%
#   tidyr::pivot_wider(
#     names_from = transcript_type,
#     values_from = c(rho, n)
#   ) %>%
#   dplyr::filter(
#     !is.na(rho_lncRNA),
#     !is.na(rho_protein_coding)
#   ) %>%
#   dplyr::mutate(
#     p_value = mapply(
#       fisher_z_test,
#       rho_lncRNA,
#       rho_protein_coding,
#       n_lncRNA,
#       n_protein_coding
#     )
#   ) %>%
#   dplyr::mutate(
#     p_adj = p.adjust(p_value, method = "BH"),
#     signif_label = ifelse(p_adj < 0.05, "*", "NS")
#   )
# 
# # Clean output table
# cor_tests <- test_biotype
# cor_tests
# 
# # Compute delta rho and label per comparison
# label_df <- test_biotype %>%
#   dplyr::mutate(
#     delta_rho = abs(rho_protein_coding - rho_lncRNA)
#   ) %>%
#   dplyr::group_by(comparison) %>%
#   dplyr::summarise(
#     delta_rho = mean(delta_rho, na.rm = TRUE),
#     signif = ifelse(any(p_adj < 0.05), "*", "NS"),
#     .groups = "drop"
#   ) %>%
#   dplyr::left_join(
#     cor_df %>%
#       dplyr::group_by(comparison) %>%
#       dplyr::summarise(
#         y_pos = max(rho, na.rm = TRUE) + 0.07,
#         .groups = "drop"
#       ),
#     by = "comparison"
#   ) %>%
#   dplyr::rowwise() %>%
#   dplyr::mutate(
#     label = list(
#       if (signif == "*") {
#         bquote("*" ~ "(" * Delta * rho == .(round(delta_rho, 2)) * ")")
#       } else {
#         bquote("NS" ~ "(" * Delta * rho == .(round(delta_rho, 2)) * ")")
#       }
#     )
#   ) %>%
#   dplyr::ungroup()
# 
# # Line plot
# p_line <- ggplot2::ggplot(
#   cor_df,
#   ggplot2::aes(
#     x = comparison,
#     y = rho,
#     group = group
#   )
# ) +
#   
#   # lines
#   ggplot2::geom_line(
#     ggplot2::aes(
#       color = transcript_type,
#       linetype = regulation
#     ),
#     linewidth = 1
#   ) +
#   
#   # points
#   ggplot2::geom_point(
#     ggplot2::aes(
#       color = transcript_type,
#       shape = regulation
#     ),
#     size = 3
#   ) +
#   
#   # colors
#   ggplot2::scale_color_manual(
#     values = c(
#       "lncRNA" = "#41521F",
#       "protein_coding" = "#04F06A"
#     )
#   ) +
#   
#   # labels
#   ggplot2::labs(
#     x = "Comparison",
#     y = expression("Spearman " * rho),
#     color = "Transcript type",
#     linetype = "Regulation",
#     shape = "Regulation"
#   ) +
#   
#   # annotation (Δρ + significance)
#   ggplot2::geom_text(
#     data = label_df,
#     ggplot2::aes(
#       x = comparison,
#       y = y_pos,
#       label = label
#     ),
#     inherit.aes = FALSE,
#     size = 2.6,
#     fontface = "bold"
#   ) +
#   
#   ggplot2::theme_bw(base_size = 12) +
#   ggplot2::theme(
#     legend.position = "right",
#     panel.grid.minor = ggplot2::element_blank(),
#     
#     # rotate x axis labels
#     axis.text.x = ggplot2::element_text(
#       angle = 45,
#       hjust = 1
#     )
#   )
# 
# # Visualize line plot
# p_line
# 
# # Save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_corr_exon_length_line.pdf",
#   plot = p_line,
#   width = 4,
#   height = 3.3
# )
# 
# 
# # 7. Cross biotypes distributions ----------------------------------------------
# # Count number of exons per transcript
# exon_counts <- tibble::tibble(
#   transcript_id = names(exons_by_tx),
#   n_exons = as.integer(base::lengths(exons_by_tx))
# )
# 
# # Merging exon counts
# txtogene_vh48_extended <- txtogene_vh48 %>%
#   dplyr::left_join(
#     exon_counts,
#     by = "transcript_id"
#   )
# 
# # Removing cols
# txtogene_exons_label <- txtogene_vh48_extended %>%
#   dplyr::select(1, 2, 5, 6, 8, 9)
# 
# # Convert GRangesList to GRanges
# exons_gr <- unlist(exons_by_tx, use.names = TRUE)
# 
# # Build dataframe
# exons_df <- data.frame(
#   transcript_id = names(exons_gr),
#   seqnames = as.character(GenomicRanges::seqnames(exons_gr)),
#   start = GenomicRanges::start(exons_gr),
#   end = GenomicRanges::end(exons_gr),
#   width = GenomicRanges::width(exons_gr),
#   strand = as.character(GenomicRanges::strand(exons_gr))
# )
# 
# # Optional: add exon rank (position within transcript)
# exons_df$exon_rank <- ave(
#   exons_df$start,
#   exons_df$transcript_id,
#   FUN = function(x) rank(x, ties.method = "first")
# )
# 
# # View result
# head(exons_df)
# 
# # Merging exon counts
# exons_df_full <- exons_df %>%
#   dplyr::left_join(
#     txtogene_exons_label,
#     by = "transcript_id"
#   )
# 
# # Add regulation column to DET
# DET_plot <- DET_filtered %>%
#   dplyr::mutate(
#     regulation = dplyr::if_else(log2FC > 0, "up", "down")
#   )
# 
# # Filtering cols
# txtogene_extended_small <- txtogene_vh48_extended %>%
#   dplyr::select(1, 2, 9)
# 
# # Merge transcript-level features
# tx_features <- DET_plot %>%
#   dplyr::left_join(
#     txtogene_extended_small,
#     by = "transcript_id"
#   ) %>%
#   dplyr::mutate(
#     group = paste(transcript_type, regulation, sep = "_")
#   ) %>%
#   dplyr::filter(
#     transcript_type %in% c("protein_coding", "lncRNA")
#   )
# 
# # Adjusting
# tx_features <- tx_features %>%
#   dplyr::mutate(
#     tx_length = as.numeric(tx_length)
#   )
# 
# # Prepare exon-level features
# exon_features <- exons_df_full %>%
#   dplyr::left_join(
#     DET_plot %>% dplyr::select(transcript_id, comparison, log2FC),
#     by = "transcript_id",
#     relationship = "many-to-many"
#   ) %>%
#   dplyr::mutate(
#     regulation = dplyr::if_else(log2FC > 0, "up", "down"),
#     group = paste(transcript_type, regulation, sep = "_")
#   ) %>%
#   dplyr::filter(
#     transcript_type %in% c("protein_coding", "lncRNA"),
#     !is.na(comparison)
#   )
# 
# # Transcript-level (n_exons, tx_length)
# tx_long <- tx_features %>%
#   dplyr::select(comparison, group, n_exons, tx_length) %>%
#   tidyr::pivot_longer(
#     cols = c(n_exons, tx_length),
#     names_to = "feature",
#     values_to = "value"
#   )
# 
# # Exon-level (width)
# exon_long <- exon_features %>%
#   dplyr::select(comparison, group, width) %>%
#   dplyr::mutate(feature = "exon_width", value = width) %>%
#   dplyr::select(comparison, group, feature, value)
# 
# # Combine
# plot_df <- dplyr::bind_rows(tx_long, exon_long)
# 
# # Ordering factors
# plot_df$group <- factor(
#   plot_df$group,
#   levels = c(
#     "protein_coding_up",
#     "protein_coding_down",
#     "lncRNA_up",
#     "lncRNA_down"
#   )
# )
# 
# plot_df$feature <- factor(
#   plot_df$feature,
#   levels = c("n_exons", "tx_length", "exon_width")
# )
# 
# plot_df$comparison <- factor(
#   plot_df$comparison,
#   levels = c("D0_D04", "D04_D09", "D09_D37")
# )
# 
# # Including transcript_type
# plot_df <- plot_df %>%
#   dplyr::mutate(
#     transcript_type = dplyr::if_else(
#       grepl("^protein_coding", group),
#       "protein_coding",
#       "lncRNA"
#     )
#   )
# 
# # Custom colors
# my_colors <- c(
#   "lncRNA" = "#41521F",
#   "protein_coding" = "#04F06A"
# )
# 
# # Plotting
# p_violin <- ggplot(plot_df, aes(x = group, y = value)) +
#   
#   # Rasterized points
#   ggrastr::geom_point_rast(
#     aes(color = transcript_type),
#     position = position_jitter(width = 0.15),
#     size = 0.25,
#     alpha = 0.4,
#     raster.dpi = 120
#   ) +
#   
#   # Violin
#   geom_violin(
#     aes(fill = transcript_type),
#     trim = TRUE,
#     scale = "width",
#     alpha = 0.7,
#     color = "black"
#   ) +
#   
#   # Boxplot
#   geom_boxplot(
#     width = 0.15,
#     outlier.shape = NA,
#     alpha = 0.8
#   ) +
#   
#   # Log scale + 10% headroom (multiplicative!)
#   scale_y_log10(
#     expand = expansion(mult = c(0.02, 0.2))
#   ) +
#   
#   # Facets
#   facet_grid(
#     rows = vars(feature),
#     cols = vars(comparison),
#     scales = "free_y"
#   ) +
#   
#   # Statistics
#   stat_compare_means(
#     method = "wilcox.test",
#     comparisons = list(
#       c("protein_coding_up", "protein_coding_down"),
#       c("lncRNA_up", "lncRNA_down"),
#       c("protein_coding_up", "lncRNA_up"),
#       c("protein_coding_down", "lncRNA_down")
#     ),
#     p.adjust.method = "fdr",
#     label = "p.signif"
#   ) +
#   
#   # Colors
#   scale_fill_manual(values = my_colors) +
#   scale_color_manual(values = my_colors) +
#   
#   # Theme
#   theme_classic(base_size = 14) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     strip.text = element_text(face = "bold"),
#     legend.position = "none"
#   ) +
#   
#   labs(
#     x = "",
#     y = "Value (log10 scale)"
#   )
# 
# 
# # Visualize
# p_violin
# 
# # Save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_features_violin.pdf",
#   plot = p_violin,
#   width = 6,
#   height = 6
# )
# 
# # Compute effect size
# effect_results <- plot_df %>%
#   dplyr::group_by(feature, comparison) %>%
#   dplyr::group_modify(~{
#     
#     df <- .x
#     
#     comparisons <- list(
#       c("protein_coding_up", "protein_coding_down"),
#       c("lncRNA_up", "lncRNA_down"),
#       c("protein_coding_up", "lncRNA_up"),
#       c("protein_coding_down", "lncRNA_down")
#     )
#     
#     purrr::map_dfr(comparisons, function(comp){
#       
#       sub_df <- df %>%
#         dplyr::filter(group %in% comp)
#       
#       g1 <- sub_df$value[sub_df$group == comp[1]]
#       g2 <- sub_df$value[sub_df$group == comp[2]]
#       
#       # Remove non-finite values
#       g1 <- g1[is.finite(g1)]
#       g2 <- g2[is.finite(g2)]
#       
#       # Check minimum size
#       if(length(g1) > 1 && length(g2) > 1){
#         
#         # Compute effect size
#         eff <- rstatix::wilcox_effsize(
#           data.frame(
#             value = c(g1, g2),
#             group = factor(
#               rep(c("g1", "g2"), c(length(g1), length(g2)))
#             )
#           ),
#           value ~ group
#         )$effsize
#         
#         # Direction from medians
#         direction <- sign(median(g1) - median(g2))
#         
#         tibble::tibble(
#           group1 = comp[1],
#           group2 = comp[2],
#           estimate = eff * direction
#         )
#         
#       } else {
#         
#         # Return NA if insufficient data
#         tibble::tibble(
#           group1 = comp[1],
#           group2 = comp[2],
#           estimate = NA_real_
#         )
#       }
#     })
#   }) %>%
#   dplyr::ungroup()
# 
# # Create readable contrast labels
# effect_results <- effect_results %>%
#   dplyr::mutate(
#     contrast = paste(group1, "vs", group2)
#   )
# 
# # Plot
# p_effect <- ggplot(effect_results, aes(x = feature, y = contrast, fill = estimate)) +
#   
#   geom_tile(color = "white") +
#   geom_text(aes(label = round(estimate, 2)), size = 3) +
#   
#   # Facet vertically
#   facet_wrap(~comparison, ncol = 1, strip.position = "left") +
#   
#   # Color scale
#   scale_fill_gradient2(
#     low = "#4575b4",
#     mid = "white",
#     high = "#d73027",
#     midpoint = 0,
#     limits = c(-1, 1)
#   ) +
#   
#   # Put contrast labels on the right
#   scale_y_discrete(position = "right") +
#   
#   theme_classic(base_size = 14) +
#   theme(
#     strip.text.y.left = element_text(angle = 90, face = "bold"),
#     strip.placement = "outside",
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     axis.text.y = element_text(hjust = 0),
#     panel.spacing = unit(1, "lines")
#   ) +
#   
#   labs(
#     x = "",
#     y = "",
#     fill = "Effect size\n(rank-biserial)"
#   )
# 
# # Visualize
# p_effect
# 
# # Save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_features_effectsize.pdf",
#   plot = p_effect,
#   width = 6.5,
#   height = 5.5
# )
# 
# 
# # 8. Cross comparison distributions --------------------------------------------
# # Re-combine
# plot_df <- dplyr::bind_rows(tx_long, exon_long)
# 
# # Split the group column into transcript_type and regulation
# plot_df <- plot_df %>%
#   tidyr::extract(
#     col = group,
#     into = c("transcript_type", "regulation"),
#     regex = "^(.*)_([^_]+)$",
#     remove = FALSE
#   )
# 
# # Create separate variables
# plot_df <- plot_df %>%
#   dplyr::mutate(
#     transcript_type = factor(
#       transcript_type,
#       levels = c("protein_coding","lncRNA")
#     ),
#     regulation = factor(
#       regulation,
#       levels = c("up","down")
#     ),
#     comparison = factor(
#       comparison,
#       levels = c("D0_D04","D04_D09","D09_D37")
#     ),
#     feature = factor(
#       feature,
#       levels = c("n_exons","tx_length","exon_width")
#     )
#   )
# 
# # Create violin
# p_violin <- ggplot2::ggplot(
#   plot_df,
#   ggplot2::aes(
#     x = comparison,
#     y = value
#   )
# ) +
#   
#   ggrastr::geom_point_rast(
#     ggplot2::aes(color = transcript_type),
#     position = ggplot2::position_jitter(width = .15),
#     alpha = .35,
#     size = .25
#   ) +
#   
#   ggplot2::geom_violin(
#     ggplot2::aes(fill = transcript_type),
#     alpha = .7,
#     color = "black",
#     scale = "width"
#   ) +
#   
#   ggplot2::geom_boxplot(
#     width = .15,
#     outlier.shape = NA
#   ) +
#   
#   ggplot2::facet_grid(
#     feature ~ transcript_type + regulation,
#     scales = "free_y"
#   ) +
#   
#   ggplot2::scale_y_log10(
#     expand = ggplot2::expansion(mult = c(.02,.15))
#   ) +
#   
#   ggpubr::stat_compare_means(
#     method = "wilcox.test",
#     comparisons = list(
#       c("D0_D04","D04_D09"),
#       c("D04_D09","D09_D37"),
#       c("D0_D04","D09_D37")
#     ),
#     p.adjust.method = "fdr",
#     label = "p.signif"
#   ) +
#   
#   ggplot2::scale_fill_manual(values = my_colors) +
#   ggplot2::scale_color_manual(values = my_colors) +
#   
#   # Theme
#   theme_classic(base_size = 14) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     strip.text = element_text(face = "bold"),
#     legend.position = "none"
#   ) +
#   
#   labs(
#     x = "",
#     y = "Value (log10 scale)"
#   )
# 
# # Print
# p_violin
# 
# # Save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_features_violin_crosstime.pdf",
#   plot = p_violin,
#   width = 6,
#   height = 6
# )
# 
# # Compute effect size
# effect_results <- plot_df %>%
#   dplyr::group_by(feature, transcript_type, regulation) %>%
#   dplyr::group_modify(~{
#     
#     df <- .x
#     
#     comparisons <- list(
#       c("D0_D04","D04_D09"),
#       c("D04_D09","D09_D37"),
#       c("D0_D04","D09_D37")
#     )
#     
#     purrr::map_dfr(comparisons, function(comp){
#       
#       sub_df <- df %>%
#         dplyr::filter(
#           comparison %in% comp
#         )
#       
#       g1 <- sub_df$value[sub_df$comparison==comp[1]]
#       g2 <- sub_df$value[sub_df$comparison==comp[2]]
#       
#       # Remove non-finite values
#       g1 <- g1[is.finite(g1)]
#       g2 <- g2[is.finite(g2)]
#       
#       # Check minimum size
#       if(length(g1) > 1 && length(g2) > 1){
#         
#         # Compute effect size
#         eff <- rstatix::wilcox_effsize(
#           data.frame(
#             value = c(g1, g2),
#             group = factor(
#               rep(c("g1", "g2"), c(length(g1), length(g2)))
#             )
#           ),
#           value ~ group
#         )$effsize
#         
#         # Direction from medians
#         direction <- sign(median(g1) - median(g2))
#         
#         tibble::tibble(
#           group1 = comp[1],
#           group2 = comp[2],
#           estimate = eff * direction
#         )
#         
#       } else {
#         
#         # Return NA if insufficient data
#         tibble::tibble(
#           group1 = comp[1],
#           group2 = comp[2],
#           estimate = NA_real_
#         )
#       }
#     })
#   }) %>%
#   dplyr::ungroup()
# 
# # Create readable contrast labels
# effect_results <- effect_results %>%
#   dplyr::mutate(
#     contrast = paste(group1, "vs", group2)
#   )
# 
# # Plot
# p_effect <- ggplot2::ggplot(
#   effect_results,
#   ggplot2::aes(
#     feature,
#     contrast,
#     fill = estimate
#   )
# )+
#   
#   ggplot2::geom_tile(color="white")+
#   
#   ggplot2::geom_text(
#     ggplot2::aes(label=sprintf("%.2f",estimate)),
#     size=3
#   )+
#   
#   ggplot2::facet_grid(
#     transcript_type ~ regulation
#   )+
#   
#   ggplot2::scale_fill_gradient2(
#     low="#4575b4",
#     mid="white",
#     high="#d73027",
#     midpoint=0,
#     limits=c(-1,1)
#   ) +
#   
#   # Put contrast labels on the right
#   scale_y_discrete(position = "left") +
#   
#   theme_classic(base_size = 14) +
#   theme(
#     strip.text.y.left = element_text(angle = 90, face = "bold"),
#     strip.placement = "outside",
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     axis.title.x = element_text(size = 8, face = "bold"),
#     axis.title.y = element_text(face = "bold"),
#     axis.text.y = element_text(hjust = 0),
#     panel.spacing = unit(1, "lines")
#   ) +
#   
#   labs(
#     x = "",
#     y = "",
#     fill = "Effect size\n(rank-biserial)"
#   )
# 
# # Visualize
# p_effect
# 
# # Save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_features_effectsize_crosstime.pdf",
#   plot = p_effect,
#   width = 6.5,
#   height = 4
# )
# 
# 
# # 9. (UPvsDOWN) exon number ----------------------------------------------------
# # DET_filtered must contain n_exons column created in section 5
# # Prepare DET data
# det_tx <- DET_filtered %>%
#   
#   # filter relevant data
#   dplyr::filter(
#     transcript_type %in% c("protein_coding", "lncRNA"),
#     comparison %in% c("D0_D04", "D04_D09", "D09_D37"),
#     !is.na(n_exons),
#     !is.na(log2FC),
#     log2FC != 0
#   ) %>%
#   
#   # create variables
#   dplyr::mutate(
#     n_exons = as.numeric(n_exons),
#     regulation = dplyr::if_else(log2FC > 0, "Upregulated", "Downregulated")
#   ) %>%
#   
#   # keep columns
#   dplyr::select(
#     transcript_name,
#     comparison,
#     transcript_type,
#     regulation,
#     n_exons
#   )
# 
# # factor ordering
# det_tx$comparison <- factor(
#   det_tx$comparison,
#   levels = c("D0_D04", "D04_D09", "D09_D37")
# )
# 
# det_tx$transcript_type <- factor(
#   det_tx$transcript_type,
#   levels = c("lncRNA", "protein_coding")
# )
# 
# det_tx$regulation <- factor(
#   det_tx$regulation,
#   levels = c("Upregulated", "Downregulated")
# )
# 
# # compute 98th percentile per transcript type
# x_limits <- det_tx %>%
#   dplyr::group_by(transcript_type) %>%
#   dplyr::summarise(
#     q98 = quantile(n_exons, 0.98, na.rm = TRUE),
#     .groups = "drop"
#   )
# 
# # join limits back to dataset
# det_tx <- det_tx %>%
#   dplyr::left_join(x_limits, by = "transcript_type")
# 
# # filter to keep only values within the 98th percentile
# det_tx_filt <- det_tx %>%
#   dplyr::filter(n_exons <= q98)
# 
# # create ridge plot
# p_exon_ridge <- ggplot2::ggplot(
#   det_tx_filt,
#   ggplot2::aes(
#     x = n_exons,
#     y = comparison,
#     fill = transcript_type,
#     color = transcript_type,
#     group = interaction(comparison, transcript_type)
#   )
# ) +
#   
#   # ridge densities
#   ggridges::geom_density_ridges(
#     ggplot2::aes(height = after_stat(density)),
#     stat = "density",
#     alpha = 0.5,
#     scale = 1.2,
#     rel_min_height = 0.01,
#     linewidth = 0.6
#   ) +
#   
#   # facet by regulation
#   ggplot2::facet_wrap(
#     ~ regulation,
#     nrow = 1,
#     scales = "free_x"
#   ) +
#   
#   # colors
#   ggplot2::scale_fill_manual(
#     values = c(
#       "protein_coding" = "#04F06A",
#       "lncRNA" = "#41521F"
#     )
#   ) +
#   
#   ggplot2::scale_color_manual(
#     values = c(
#       "protein_coding" = "#03B550",
#       "lncRNA" = "#232C11"
#     )
#   ) +
#   
#   # labels
#   ggplot2::labs(
#     x = "Number of exons",
#     y = "Comparison",
#     fill = "Transcript type",
#     color = "Transcript type"
#   ) +
#   
#   # styling
#   ggplot2::scale_x_continuous(expand = c(0, 0)) +
#   ggplot2::scale_y_discrete(expand = c(0, 0)) +
#   ggplot2::coord_cartesian(clip = "off") +
#   
#   ggridges::theme_ridges(
#     grid = FALSE,
#     center_axis_labels = TRUE
#   ) +
#   
#   ggplot2::theme(
#     strip.text = ggplot2::element_text(size = 13, face = "bold"),
#     legend.position = "right",
#     axis.text.x = ggplot2::element_text(
#       angle = 45,
#       hjust = 1,
#       vjust = 1
#     )
#   )
# 
# # visualize
# p_exon_ridge
# 
# # save
# ggplot2::ggsave(
#   filename = "/home/allanca/neurodev_proj/images/DET_n_exons_up_down.pdf",
#   plot = p_exon_ridge,
#   width = 6,
#   height = 3
# )
# 
# 
