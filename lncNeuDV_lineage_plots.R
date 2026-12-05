#remotes::install_github("luciorq/isoformic")
#BiocManager::install("fishpond")
#BiocManager::install("tximport")
#BiocManager::install("tximeta")
#BiocManager::install("DESeq2")
#BiocManager::install("ComplexHeatmap")
#BiocManager::install("ggtree")
#BiocManager::install("variancePartition")
#install.packages("patchwork", type = "source")
#install.packages("remotes")
#install.packages("BiocManager")
#install.packages("ComplexUpset")
#install.packages("magick")
#install.packages("ggdist")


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
library(ComplexUpset)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ggdendro)
library(patchwork)
library(variancePartition)
library(BiocParallel)
library(edgeR)
library(ggbeeswarm)
library(ggdist)
library(ggrastr)


# 1. Upload data ---------------------------------------------------------------
# Set path to DET tables
path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/"

# List all DET CSV files
arquivos_csv <- base::list.files(path = path, pattern = "^DET_se_.*\\.csv$", full.names = TRUE)

# Initialize list to store FULL dataframes
df_list_full <- list()

# Loop through files to read and store full data
for (arquivo in arquivos_csv) {
  
  # Extract base filename without extension
  nome_base <- tools::file_path_sans_ext(base::basename(arquivo))
  
  # Remove prefix "DET_se_"
  nome_df <- base::sub("^DET_se_", "", nome_base)
  
  # Read CSV file
  df <- utils::read.csv(arquivo)
  
  # Store full dataframe in list
  df_list_full[[nome_df]] <- df
}

# Bind all dataframes and add cell_line + comparison
df_full <- purrr::map2_dfr(
  df_list_full,
  names(df_list_full),
  ~ .x |>
    dplyr::mutate(
      cell_line = sub("_D.*$", "", .y),
      comparison = sub("^.*?(_?D)", "D", .y)
    )
)

# Save table
write.csv(
  df_full,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_per_line.csv",
  row.names = FALSE
)

# Reading TPM dataframe
TPM_df <- read.csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Setting rownames
rownames(TPM_df) <- TPM_df$X
TPM_df$X <- NULL

# Reading metadata
meta_df <- readr::read_csv("/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv") |>
  dplyr::select(Run, cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()

# Save overlap table
write.csv(
  meta_df,
  "/home/allanca/neurodev_proj/neurodev_meta/metadata_adj.csv",
  row.names = FALSE
)


# 2. Filtering -----------------------------------------------------------------
# Filter dataframes by qvalue < 0.05 and absolute log2FC > 1
df_list_filt <- base::lapply(df_list_full, function(df) {
  
  # Keep only significant rows with strong fold change
  df[df$qvalue < 0.05 & abs(df$log2FC) > 2, ]
})

# Colors (edit freely)
sex_colors <- c(
  "XY" = "#FFAC81",
  "XX" = "#00C49A"
)


# 3. Stackbarplots -------------------------------------------------------------
# Initialize list to store summarized results
resumo_list <- list()

# Loop through filtered dataframes
for (nome_df in base::names(df_list_filt)) {
  
  # Extract dataframe
  df <- df_list_filt[[nome_df]]
  
  # Skip if dataframe is empty
  if (base::nrow(df) == 0) next
  
  # Extract lineage from name
  linhagem <- base::sub("_D[0-9]+_D[0-9]+$", "", nome_df)
  
  # Extract comparison from name
  comparacao <- base::sub("^.*_(D[0-9]+_D[0-9]+)$", "\\1", nome_df)
  
  # Count transcript types
  resumo <- base::as.data.frame(base::table(df$transcript_type))
  
  # Rename columns
  base::colnames(resumo) <- c("transcript_type", "count")
  
  # Calculate proportions
  resumo$proportion <- resumo$count / base::sum(resumo$count)
  
  # Add lineage info
  resumo$linhagem <- linhagem
  
  # Add comparison info
  resumo$comparacao <- comparacao
  
  # Store summary
  resumo_list[[nome_df]] <- resumo
}

# Merge all summaries into one dataframe
resumo_final <- base::do.call(base::rbind, resumo_list)

# Identify top transcript types by total count
top_transcript_types <- resumo_final |>
  dplyr::group_by(transcript_type) |>
  dplyr::summarise(total = base::sum(count)) |>
  dplyr::arrange(dplyr::desc(total)) |>
  dplyr::slice_head(n = 5) |>
  dplyr::pull(transcript_type)

# Convert to character vector
top_transcript_types <- base::as.character(top_transcript_types)

# Collapse non-top categories into "Others"
resumo_final$transcript_type <- base::ifelse(
  resumo_final$transcript_type %in% top_transcript_types,
  base::as.character(resumo_final$transcript_type),
  "Others"
)

# Set factor order for plotting
resumo_final$transcript_type <- base::factor(
  resumo_final$transcript_type,
  levels = c(
    "protein_coding",
    "lncRNA",
    "retained_intron",
    "protein_coding_CDS_not_defined",
    "nonsense_mediated_decay",
    "Others"
  )
)

# Define color palette
cores <- c(
  "protein_coding" = "#04F06A",
  "retained_intron" = "#F3E5CE",
  "lncRNA" = "#41521F",
  "protein_coding_CDS_not_defined" = "#6F315E",
  "nonsense_mediated_decay" = "#A882DD",
  "Others" = "#00120B"
)

# Create stacked barplot
p1 <- ggplot2::ggplot(resumo_final, ggplot2::aes(x = linhagem, y = proportion, fill = transcript_type)) +
  
  # Add bars
  ggplot2::geom_bar(stat = "identity") +
  
  # Facet vertically by comparison
  ggplot2::facet_grid(comparacao ~ ., scales = "fixed") +
  
  # Apply manual colors
  ggplot2::scale_fill_manual(values = cores) +
  
  # Add labels
  ggplot2::labs(
    x = "Lineage",
    y = "Biotype proportion",
    fill = "Transcript biotype"
  ) +
  
  # Apply theme
  ggplot2::theme_bw(base_size = 14) +
  
  # Customize theme elements
  ggplot2::theme(
    strip.text.y.right = ggplot2::element_text(angle = 270, face = "bold"),
    strip.placement = "outside",
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
  )

# Print plot
print(p1)

# Save plot to file
ggplot2::ggsave(
  filename = base::paste0("/home/allanca/neurodev_proj/images/lineage_DETs_biotype.pdf"),
  plot = p1,
  width = 6,
  height = 4.5
)


# 4. UP/DOWN stackbar plots ----------------------------------------------------
# Initialize list to store summaries
summary_list <- list()

# Loop through filtered dataframes
for (df_name in base::names(df_list_filt)) {
  
  # Extract filtered dataframe
  y <- df_list_filt[[df_name]]
  
  # Skip empty dataframes
  if (base::nrow(y) == 0) next
  
  # Keep only lncRNA and protein_coding
  sub_df <- y[y$transcript_type %in% c("lncRNA", "protein_coding"), ]
  
  # Skip if nothing left
  if (base::nrow(sub_df) == 0) next
  
  # Classify regulation direction
  sub_df$Direction <- base::ifelse(sub_df$log2FC > 0, "UP", "DOWN")
  
  # Count per transcript_type + direction
  resumo <- base::as.data.frame(
    base::table(sub_df$transcript_type, sub_df$Direction)
  )
  
  # Rename columns
  base::colnames(resumo) <- c("transcript_type", "Direction", "Count")
  
  # Convert DOWN counts to negative
  resumo$Count_plot <- base::ifelse(resumo$Direction == "DOWN",
                                    -resumo$Count,
                                    resumo$Count)
  
  # Extract lineage
  resumo$linhagem <- base::sub("_D[0-9]+_D[0-9]+$", "", df_name)
  
  # Extract comparison
  resumo$comparacao <- base::sub("^.*_(D[0-9]+_D[0-9]+)$", "\\1", df_name)
  
  # Store
  summary_list[[df_name]] <- resumo
}

# Merge all summaries
summary_all <- base::do.call(base::rbind, summary_list)

# Plotting
p2 <- ggplot2::ggplot(
  summary_all,
  ggplot2::aes(x = linhagem, y = Count_plot, fill = Direction)
) +
  
  # Bars
  ggplot2::geom_col(width = 0.5) +
  
  # Labels
  ggplot2::geom_text(
    ggplot2::aes(
      label = Count,
      vjust = ifelse(Count_plot > 0, -0.3, 1.3)
    ),
    size = 3.5,
    fontface = "bold"
  ) +
  
  # Zero reference line
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.4) +
  
  # Facet (free per transcript_type)
  ggplot2::facet_grid(
    transcript_type ~ comparacao,
    scales = "free_y"
  ) +
  
  # Add 10% padding above and below per panel
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0.3, 0.3))
  ) +
  
  # Colors
  ggplot2::scale_fill_manual(
    values = c("UP" = "#d73027", "DOWN" = "#4575b4")
  ) +
  
  # Labels
  ggplot2::labs(
    x = "Lineage",
    y = "# DETs",
    fill = "Regulation"
  ) +
  
  # Theme
  ggplot2::theme_bw(base_size = 14) +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold"),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(hjust = 0.5)
  )

# Print plot
print(p2)

# Save plot
ggplot2::ggsave(
  filename = base::paste0("/home/allanca/neurodev_proj/images/lineage_DETs_number.pdf"),
  plot = p2,
  width = 9,
  height = 4.5
)


# 5. (lncRNA) Upset plots ------------------------------------------------------
# Initialize lists
up_sets <- list()
down_sets <- list()

# Define comparisons
comparacoes <- c("D0_D04", "D04_D09", "D09_D37")

# Collect sets per comparison
for (df_name in base::names(df_list_filt)) {
  
  df <- df_list_filt[[df_name]]
  if (base::nrow(df) == 0) next
  
  lnc_df <- dplyr::filter(df, transcript_type == "lncRNA")
  if (base::nrow(lnc_df) == 0) next
  
  comparacao <- base::sub("^.*_(D[0-9]+_D[0-9]+)$", "\\1", df_name)
  linhagem  <- base::sub(paste0("_", comparacao, "$"), "", df_name)
  
  if (!(comparacao %in% comparacoes)) next
  
  up_sets[[comparacao]][[linhagem]] <- lnc_df |>
    dplyr::filter(log2FC > 0) |>
    dplyr::pull(transcript_name) |>
    base::unique()
  
  down_sets[[comparacao]][[linhagem]] <- lnc_df |>
    dplyr::filter(log2FC < 0) |>
    dplyr::pull(transcript_name) |>
    base::unique()
}

# FUNCTION TO BUILD STACKED UPSET
make_stacked_upset_ud <- function(up_sets, down_sets, title_prefix) {
  
  # Create combination matrices
  comb_list_up   <- lapply(up_sets, ComplexHeatmap::make_comb_mat)
  comb_list_down <- lapply(down_sets, ComplexHeatmap::make_comb_mat)
  
  # Use UP as reference
  ref_mat <- comb_list_up[[1]]
  comb_names <- ComplexHeatmap::comb_name(ref_mat)
  
  # Get aligned sizes
  stacked_sizes <- lapply(seq_along(comb_list_up), function(i) {
    
    up_vec <- ComplexHeatmap::comb_size(comb_list_up[[i]])[comb_names]
    down_vec <- ComplexHeatmap::comb_size(comb_list_down[[i]])[comb_names]
    
    # Replace NA with 0 (important!)
    up_vec[is.na(up_vec)] <- 0
    down_vec[is.na(down_vec)] <- 0
    
    # Combine into matrix (stacked)
    cbind(UP = up_vec, DOWN = down_vec)
  })
  
  # Build annotation with stacked bars
  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    
    D0_D04 = ComplexHeatmap::anno_barplot(
      stacked_sizes[[1]],
      gp = grid::gpar(fill = c("#d73027", "#4575b4")),
      height = grid::unit(2.5, "cm"),
      border = FALSE
    ),
    
    D04_D09 = ComplexHeatmap::anno_barplot(
      stacked_sizes[[2]],
      gp = grid::gpar(fill = c("#d73027", "#4575b4")),
      height = grid::unit(2.5, "cm"),
      border = FALSE
    ),
    
    D09_D37 = ComplexHeatmap::anno_barplot(
      stacked_sizes[[3]],
      gp = grid::gpar(fill = c("#d73027", "#4575b4")),
      height = grid::unit(2.5, "cm"),
      border = FALSE
    ),
    
    gap = grid::unit(2, "mm"),
    annotation_name_side = "left",
    annotation_name_rot = 0
  )
  
  # Build UpSet
  ComplexHeatmap::UpSet(
    ref_mat,
    top_annotation = top_ha,
    comb_col = "black",
    column_title = title_prefix,
    left_annotation = ComplexHeatmap::upset_left_annotation(
      ref_mat,
      width = grid::unit(1.5, "cm")
    )
  )
}

# Plotting
if (length(up_sets) == 3 & length(down_sets) == 3) {
  
  upset_ud <- make_stacked_upset_ud(
    up_sets,
    down_sets,
    "lncRNA regulation (UP vs DOWN)"
  )
  
  grDevices::pdf(
    "/home/allanca/neurodev_proj/images/lineage_upset_UP_DOWN_lncRNA.pdf",
    width = 10,
    height = 5
  )
  
  ComplexHeatmap::draw(upset_ud)
  
  grDevices::dev.off()
}


# 6. (all) Upset plots ------------------------------------------------------
# Initialize lists
up_sets <- list()
down_sets <- list()

# Define comparisons
comparacoes <- c("D0_D04", "D04_D09", "D09_D37")

# Collect sets per comparison
for (df_name in base::names(df_list_filt)) {
  
  # Get dataframe
  df <- df_list_filt[[df_name]]
  
  # Skip empty
  if (base::nrow(df) == 0) next
  
  # Extract comparison (robust: always last pattern D*_D*)
  comparacao <- stringr::str_extract(df_name, "D[0-9]+_D[0-9]+$")
  
  # Extract lineage by removing comparison from name
  linhagem <- stringr::str_remove(df_name, paste0("_", comparacao, "$"))
  
  # Skip unwanted comparisons
  if (!(comparacao %in% comparacoes)) next
  
  # Initialize lists if needed
  if (is.null(up_sets[[comparacao]]))   up_sets[[comparacao]]   <- list()
  if (is.null(down_sets[[comparacao]])) down_sets[[comparacao]] <- list()
  
  # UP-regulated transcripts (ALL types)
  up_sets[[comparacao]][[linhagem]] <- df |>
    dplyr::filter(log2FC > 0) |>
    dplyr::pull(transcript_name) |>
    base::unique()
  
  # DOWN-regulated transcripts (ALL types)
  down_sets[[comparacao]][[linhagem]] <- df |>
    dplyr::filter(log2FC < 0) |>
    dplyr::pull(transcript_name) |>
    base::unique()
}

# FUNCTION TO BUILD STACKED UPSET
make_stacked_upset_ud <- function(up_sets, down_sets, title_prefix) {
  
  # Create combination matrices
  comb_list_up   <- lapply(up_sets, ComplexHeatmap::make_comb_mat)
  comb_list_down <- lapply(down_sets, ComplexHeatmap::make_comb_mat)
  
  # Use first comparison as reference
  ref_mat <- comb_list_up[[1]]
  comb_names <- ComplexHeatmap::comb_name(ref_mat)
  
  # Align sizes across comparisons
  stacked_sizes <- lapply(seq_along(comb_list_up), function(i) {
    
    up_vec <- ComplexHeatmap::comb_size(comb_list_up[[i]])[comb_names]
    down_vec <- ComplexHeatmap::comb_size(comb_list_down[[i]])[comb_names]
    
    # Replace NA with 0
    up_vec[is.na(up_vec)] <- 0
    down_vec[is.na(down_vec)] <- 0
    
    # Combine UP/DOWN
    cbind(UP = up_vec, DOWN = down_vec)
  })
  
  # Build stacked bar annotations
  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    
    D0_D04 = ComplexHeatmap::anno_barplot(
      stacked_sizes[[1]],
      gp = grid::gpar(fill = c("#d73027", "#4575b4")),
      height = grid::unit(2.5, "cm"),
      border = FALSE
    ),
    
    D04_D09 = ComplexHeatmap::anno_barplot(
      stacked_sizes[[2]],
      gp = grid::gpar(fill = c("#d73027", "#4575b4")),
      height = grid::unit(2.5, "cm"),
      border = FALSE
    ),
    
    D09_D37 = ComplexHeatmap::anno_barplot(
      stacked_sizes[[3]],
      gp = grid::gpar(fill = c("#d73027", "#4575b4")),
      height = grid::unit(2.5, "cm"),
      border = FALSE
    ),
    
    gap = grid::unit(2, "mm"),
    annotation_name_side = "left",
    annotation_name_rot = 0
  )
  
  # Build UpSet plot
  ComplexHeatmap::UpSet(
    ref_mat,
    top_annotation = top_ha,
    comb_col = "black",
    column_title = title_prefix,
    left_annotation = ComplexHeatmap::upset_left_annotation(
      ref_mat,
      width = grid::unit(1.5, "cm")
    )
  )
}

# Plotting
if (length(up_sets) == 3 & length(down_sets) == 3) {
  
  upset_ud <- make_stacked_upset_ud(
    up_sets,
    down_sets,
    "All transcripts regulation (UP vs DOWN)"
  )
  
  grDevices::pdf(
    "/home/allanca/neurodev_proj/images/lineage_upset_UP_DOWN.pdf",
    width = 10,
    height = 5
  )
  
  ComplexHeatmap::draw(upset_ud)
  
  grDevices::dev.off()
}


# # 6. Hieararchical clustering --------------------------------------------------
# # Comparisons
# comparacoes <- unique(sub("^.*_(D[0-9]+_D[0-9]+)$", "\\1", names(df_list_filt)))
# comparacoes <- sort(comparacoes)
# 
# plot_list <- list()
# 
# # Loop
# for (comparacao in comparacoes) {
#   
#   comp_list <- list()
#   
#   for (df_name in names(df_list_filt)) {
#     
#     if (!grepl(comparacao, df_name)) next
#     
#     df <- df_list_filt[[df_name]]
#     if (nrow(df) == 0) next
#     
#     # Filter lncRNA
#     df <- dplyr::filter(df, transcript_type == "lncRNA")
#     if (nrow(df) == 0) next
#     
#     linhagem <- sub(paste0("_", comparacao, "$"), "", df_name)
#     
#     tmp <- df[, c("transcript_name", "log2FC")]
#     colnames(tmp)[2] <- linhagem
#     
#     comp_list[[linhagem]] <- tmp
#   }
#   
#   # Merge matrices
#   merged_df <- Reduce(function(x, y) merge(x, y, by = "transcript_name", all = TRUE), comp_list)
#   
#   rownames(merged_df) <- merged_df$transcript_name
#   merged_df$transcript_name <- NULL
#   
#   mat <- as.matrix(merged_df)
#   mat[is.na(mat)] <- 0
#   
#   # Clustering (RAW log2FC)
#   dist_mat <- stats::dist(t(mat), method = "euclidean")
#   hc <- stats::hclust(dist_mat, method = "ward.D2")
#   
#   # Convert to dendrogram data
#   dend_data <- ggdendro::dendro_data(hc)
#   
#   # Extract labels
#   labels_df <- dend_data$labels
#   
#   # Match metadata
#   labels_df$cell_line <- labels_df$label
#   labels_df <- labels_df |>
#     left_join(meta_df, by = "cell_line")
#   
#   # Plot
#   p <- ggplot() +
#     
#     # dendrogram segments (THICKER LINES)
#     geom_segment(
#       data = dend_data$segments,
#       aes(x = y, y = x, xend = yend, yend = xend),
#       linewidth = 1.1   
#     ) +
#     
#     # labels (SHIFTED LEFT + BOLD)
#     geom_text(
#       data = labels_df,
#       aes(
#         x = -max(dend_data$segments$y) * 0.1, 
#         y = x,
#         label = label,
#         color = sex
#       ),
#       hjust = 1,
#       size = 4.5,         
#       fontface = "bold"   
#     ) +
#     
#     scale_color_manual(values = sex_colors) +
#     
#     # Expanding space
#     scale_x_continuous(
#       limits = c(-max(dend_data$segments$y) * 2, max(dend_data$segments$y) * 4)
#     ) +
#     
#     labs(title = comparacao) +
#     
#     theme_minimal() +
#     
#     theme(
#       axis.title = element_blank(),
#       axis.text = element_blank(),
#       axis.ticks = element_blank(),
#       panel.grid = element_blank(),
#       
#       plot.title = element_text(
#         hjust = 0.5,
#         face = "bold",
#         size = 14
#       )
#     )
#   
#   plot_list[[comparacao]] <- p
# }
# 
# # Combining
# final_plot <- patchwork::wrap_plots(plot_list, ncol = 3) &
#   theme(
#     plot.margin = margin(10, 20, 10, 20)  
#   )
# 
# # Show
# print(final_plot)
# 
# # Save
# ggplot2::ggsave(
#   "/home/allanca/neurodev_proj/images/lineage_dendrograms.pdf",
#   final_plot,
#   width = 15,
#   height = 5
# )


# 7. Full comparison heatmap ---------------------------------------------------
# Extract all unique transcript names from DET tables
all_transcripts <- unique(unlist(
  base::lapply(df_list_filt, function(df) df$transcript_name)
))

# Keep only transcripts present in the expression matrix
TPM_sub <- TPM_df[rownames(TPM_df) %in% all_transcripts, , drop = FALSE]

# Standardize cell line names in the metadata
meta_df <- meta_df %>%
  dplyr::mutate(cell_line = base::gsub("-", "_", cell_line))

# Reorder metadata to match the expression matrix columns
meta_df <- meta_df[match(colnames(TPM_sub), meta_df$names), , drop = FALSE]

# Verify that metadata matches the expression matrix
stopifnot(
  !anyNA(meta_df$names),
  identical(as.character(meta_df$names), colnames(TPM_sub))
)

# Calculate z-scores independently for each transcript
TPM_z <- t(base::apply(TPM_sub, 1, function(x) {
  if (stats::sd(x, na.rm = TRUE) == 0 ||
      !is.finite(stats::sd(x, na.rm = TRUE))) {
    return(base::rep(0, length(x)))
  }
  (x - base::mean(x, na.rm = TRUE)) / stats::sd(x, na.rm = TRUE)
}))

# Restore transcript and sample names
rownames(TPM_z) <- rownames(TPM_sub)
colnames(TPM_z) <- colnames(TPM_sub)

# Replace non-finite z-scores with zero
TPM_z[!is.finite(TPM_z)] <- 0

# Create the cell-line and differentiation-day grouping variable
meta_df$group <- base::paste(
  meta_df$cell_line,
  meta_df$cell_type,
  sep = "_"
)

# Transpose the z-score matrix for group aggregation
TPM_z_t <- base::as.data.frame(base::t(TPM_z))

# Add group information to the transposed matrix
TPM_z_t$group <- meta_df$group

# Calculate the mean z-score for each transcript within each group
TPM_group <- TPM_z_t %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::where(is.numeric),
      ~ base::mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  base::as.data.frame()

# Set group names as row names
rownames(TPM_group) <- TPM_group$group

# Remove the grouping column
TPM_group$group <- NULL

# Convert the aggregated expression data to a matrix
TPM_group <- base::as.matrix(TPM_group)

# Transpose the matrix so transcripts are rows and groups are columns
TPM_heatmap <- base::t(TPM_group)

# Extract cell line names from column names
column_cell_line <- base::sub("_[^_]+$", "", colnames(TPM_heatmap))

# Extract differentiation days from column names
column_timepoint <- base::sub("^.*_", "", colnames(TPM_heatmap))

# Create column metadata from the aggregated group names
column_metadata <- data.frame(
  group = colnames(TPM_heatmap),
  cell_line = column_cell_line,
  timepoint = column_timepoint,
  stringsAsFactors = FALSE
)

# Create a unique metadata table for each aggregated group
meta_group <- meta_df %>%
  dplyr::select(group, cell_line, cell_type, sex) %>%
  dplyr::distinct()

# Check that each group has a single sex assignment
sex_check <- meta_group %>%
  dplyr::count(group) %>%
  dplyr::filter(n > 1)

# Stop if metadata are inconsistent within a group
if (nrow(sex_check) > 0) {
  stop("Some groups have inconsistent metadata. Check cell_line, cell_type, and sex.")
}

# Match sex metadata to the aggregated heatmap columns
column_metadata$sex <- meta_group$sex[
  match(column_metadata$group, meta_group$group)
]

# Verify that sex metadata are available
if (anyNA(column_metadata$sex)) {
  stop("Some heatmap groups could not be matched to sex metadata.")
}

# Set the order of differentiation days
timepoint_levels <- c("D0", "D04", "D09", "D37")

# Set differentiation days as an ordered factor
column_metadata$timepoint <- base::factor(
  column_metadata$timepoint,
  levels = timepoint_levels
)

# Order columns by cell line and differentiation day
column_order <- base::order(
  column_metadata$cell_line,
  column_metadata$timepoint
)

# Reorder the matrix and metadata consistently
TPM_heatmap <- TPM_heatmap[, column_order, drop = FALSE]
column_metadata <- column_metadata[column_order, , drop = FALSE]

# Define differentiation-day colors
time_colors <- c(
  "D0" = "#92C8C6",
  "D04" = "#66808F",
  "D09" = "#354E5A",
  "D37" = "#172127"
)

# Define sex colors
sex_levels <- base::unique(as.character(column_metadata$sex))

sex_colors <- stats::setNames(
  c("#FFAC81", "#00C49A", "#B0B0B0")[seq_along(sex_levels)],
  sex_levels
)

# Generate reproducible colors for cell lines
base::set.seed(123)

# Identify unique cell lines
unique_lines <- base::unique(column_metadata$cell_line)

# Assign colors to cell lines
line_colors <- stats::setNames(
  circlize::rand_color(
    length(unique_lines),
    luminosity = "bright"
  ),
  unique_lines
)

# Create thinner column annotations for cell line, sex, and differentiation day
column_ha <- ComplexHeatmap::HeatmapAnnotation(
  cell_line = column_metadata$cell_line,
  sex = column_metadata$sex,
  timepoint = column_metadata$timepoint,
  col = list(
    cell_line = line_colors,
    sex = sex_colors,
    timepoint = time_colors
  ),
  simple_anno_size = grid::unit(2, "mm"),
  gap = grid::unit(0.5, "mm"),
  annotation_name_gp = grid::gpar(
    fontsize = 7,
    fontface = "bold"
  ),
  annotation_legend_param = list(
    cell_line = list(title = "Cell line"),
    sex = list(title = "Sex"),
    timepoint = list(title = "Differentiation day")
  )
)

# Calculate mean z-scores for each differentiation day
mean_by_timepoint <- base::sapply(timepoint_levels, function(day) {
  selected_columns <- which(column_metadata$timepoint == day)
  
  if (length(selected_columns) == 0) {
    return(base::rep(NA_real_, nrow(TPM_heatmap)))
  }
  
  base::rowMeans(
    TPM_heatmap[, selected_columns, drop = FALSE],
    na.rm = TRUE
  )
})

# Preserve transcript names in the summary matrix
rownames(mean_by_timepoint) <- rownames(TPM_heatmap)

# Identify the differentiation day with the highest mean z-score per transcript
max_timepoint_index <- base::max.col(
  mean_by_timepoint,
  ties.method = "first"
)

# Assign each transcript to its highest-z-score differentiation-day block
transcript_block <- timepoint_levels[max_timepoint_index]

# Identify transcripts with no valid z-scores across differentiation days
all_missing <- base::rowSums(
  base::is.finite(mean_by_timepoint)
) == 0

# Assign missing transcripts to an unclassified block
transcript_block[all_missing] <- "Unclassified"

# Define the order of differentiation-day blocks
block_levels <- c(timepoint_levels, "Unclassified")

# Convert the block assignments to an ordered factor
transcript_block <- base::factor(
  transcript_block,
  levels = block_levels
)

# Set the number of highest-scoring transcripts to label per block
n_markers_per_block <- 3

# Define known reference markers for each differentiation day
known_markers <- list(
  D0 = c("POU5F1", "NANOG", "LIN28A", "DPPA4"),
  D04 = c("FGF5", "POU3F1", "SOX1", "PAX6"),
  D09 = c("NES", "SOX1", "PAX6", "HES5"),
  D37 = c("MAP2", "TUBB3", "RBFOX3", "SYN1")
)

# Extract gene symbols from transcript names (e.g., MAP2-201 -> MAP2)
transcript_gene_names <- base::sub(
  "-[^-]+$",
  "",
  rownames(TPM_heatmap)
)

# Initialize the marker index vector
marker_indices <- integer(0)

# Initialize a table recording the reason for each marker label
marker_table <- data.frame(
  transcript = character(0),
  day = character(0),
  marker_type = character(0),
  stringsAsFactors = FALSE
)

# Select the top transcripts and known marker isoforms for each differentiation day
for (day in timepoint_levels) {
  
  # Identify transcripts assigned to the current differentiation-day block
  candidates <- which(
    transcript_block == day &
      base::is.finite(mean_by_timepoint[, day])
  )
  
  # Rank transcripts by mean z-score within their assigned block
  candidates <- candidates[
    base::order(
      mean_by_timepoint[candidates, day],
      decreasing = TRUE
    )
  ]
  
  # Select the top three transcripts for this block
  top_indices <- utils::head(
    candidates,
    n_markers_per_block
  )
  
  # Record the top-scoring transcripts
  if (length(top_indices) > 0) {
    marker_table <- base::rbind(
      marker_table,
      data.frame(
        transcript = rownames(TPM_heatmap)[top_indices],
        day = day,
        marker_type = "Top z-score",
        stringsAsFactors = FALSE
      )
    )
  }
  
  # Identify transcripts belonging to known marker genes for this day
  known_genes <- known_markers[[day]]
  
  known_gene_indices <- base::which(
    transcript_gene_names %in% known_genes &
      base::is.finite(mean_by_timepoint[, day])
  )
  
  # Select the highest-z-score transcript isoform for each known marker gene
  if (length(known_gene_indices) > 0) {
    
    # Group candidate transcript indices by gene symbol
    indices_by_gene <- base::split(
      known_gene_indices,
      transcript_gene_names[known_gene_indices]
    )
    
    # Select the highest-scoring isoform for each marker gene
    known_indices <- base::vapply(
      indices_by_gene,
      function(indices) {
        indices[
          base::which.max(mean_by_timepoint[indices, day])
        ]
      },
      integer(1)
    )
    
    # Record the selected known marker transcripts
    marker_table <- base::rbind(
      marker_table,
      data.frame(
        transcript = rownames(TPM_heatmap)[known_indices],
        day = day,
        marker_type = "Known marker",
        stringsAsFactors = FALSE
      )
    )
  }
}

# Remove duplicate transcript labels while retaining marker annotations
marker_table <- marker_table %>%
  dplyr::group_by(transcript) %>%
  dplyr::summarise(
    day = base::paste(base::unique(day), collapse = "/"),
    marker_type = base::paste(
      base::unique(marker_type),
      collapse = " + "
    ),
    .groups = "drop"
  )

# Match selected marker names to their row indices in the heatmap matrix
marker_indices <- base::match(
  marker_table$transcript,
  rownames(TPM_heatmap)
)

# Remove any unmatched indices
valid_indices <- !is.na(marker_indices)
marker_indices <- marker_indices[valid_indices]
marker_table <- marker_table[valid_indices, , drop = FALSE]

# Identify known marker genes represented in the heatmap
matched_known <- base::intersect(
  base::unlist(known_markers, use.names = FALSE),
  transcript_gene_names
)

# Identify known marker genes absent from the heatmap
missing_known <- base::setdiff(
  base::unlist(known_markers, use.names = FALSE),
  matched_known
)

# Report known marker genes that were not found
if (length(missing_known) > 0) {
  message(
    "Known marker genes not found in the heatmap: ",
    base::paste(missing_known, collapse = ", ")
  )
}

# Sort marker indices by their matrix row positions
marker_order <- base::order(marker_indices)
marker_indices <- marker_indices[marker_order]
marker_table <- marker_table[marker_order, , drop = FALSE]

# Create repelled marker labels with connector lines
marker_ha <- ComplexHeatmap::rowAnnotation(
  markers = ComplexHeatmap::anno_mark(
    at = marker_indices,
    labels = marker_table$transcript,
    side = "right",
    labels_gp = grid::gpar(
      fontsize = 6,
      fontface = "italic"
    ),
    link_gp = grid::gpar(
      col = "grey50",
      lwd = 0.5
    ),
    link_width = grid::unit(3, "mm"),
    padding = grid::unit(1, "mm")
  ),
  width = grid::unit(32, "mm")
)

# Define the symmetric z-score color scale
col_fun <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("purple", "black", "yellow")
)

# Open a PDF device for the heatmap
grDevices::pdf(
  "/home/allanca/neurodev_proj/images/lineage_TPM_htmap.pdf",
  width = 5,
  height = 5,
  useDingbats = FALSE
)

# Draw the transposed heatmap with clustered transcript blocks and marker labels
ht <- ComplexHeatmap::Heatmap(
  TPM_heatmap,
  name = "Z-score",
  col = col_fun,
  
  # Display cell line, sex, and differentiation day above the columns
  top_annotation = column_ha,
  
  # Display repelled marker labels on the right
  right_annotation = marker_ha,
  
  # Hide default transcript labels
  show_row_names = FALSE,
  
  # Retain transcript clustering without showing its dendrogram
  cluster_rows = TRUE,
  show_row_dend = FALSE,
  
  # Cluster columns independently
  cluster_columns = TRUE,
  
  # Separate transcripts according to their highest mean z-score day
  row_split = transcript_block,
  cluster_row_slices = FALSE,
  row_gap = grid::unit(1.5, "mm"),
  
  # Hide block titles and column labels
  row_title = NULL,
  show_column_names = FALSE,
  column_title = NULL,
  
  # Use rasterization for efficient rendering
  use_raster = TRUE,
  raster_quality = 3,
  
  # Configure the z-score legend
  heatmap_legend_param = list(
    title = "Z-score",
    at = c(-2, -1, 0, 1, 2)
  )
)

# Draw the heatmap
ComplexHeatmap::draw(ht)

# Close the PDF device
grDevices::dev.off()


# 8. lncRNA comparison heatmap -------------------------------------------------
# Extract all unique lncRNA transcript names from DET tables
all_transcripts <- unique(unlist(
  base::lapply(df_list_filt, function(df) {
    
    # Keep only lncRNAs
    df_lnc <- df[df$transcript_type == "lncRNA", ]
    
    # Return transcript names
    df_lnc$transcript_name
  })
))


# Keep only transcripts present in TPM dataframe
TPM_sub <- TPM_df[rownames(TPM_df) %in% all_transcripts, ]

# Ensure metadata matches TPM columns
meta_df <- meta_df %>%
  dplyr::mutate(cell_line = base::gsub("-", "_", cell_line))

# Reorder metadata to match TPM columns
meta_df <- meta_df[match(colnames(TPM_sub), meta_df$names), ]

# Apply z-score per row (transcript)
TPM_z <- t(apply(TPM_sub, 1, function(x) {
  (x - mean(x)) / stats::sd(x)
}))


# Replace NaN (genes with zero variance) with 0
TPM_z[is.na(TPM_z)] <- 0

# Create grouping variable
meta_df$group <- paste(meta_df$cell_line, meta_df$cell_type, sep = "_")

# Transpose for aggregation
TPM_z_t <- as.data.frame(t(TPM_z))

# Add grouping info
TPM_z_t$group <- meta_df$group

# Aggregate mean per group
TPM_group <- TPM_z_t %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(dplyr::across(everything(), mean)) %>%
  as.data.frame()

# Set rownames
rownames(TPM_group) <- TPM_group$group

# Remove group column
TPM_group$group <- NULL

# Convert back to matrix
TPM_group <- as.matrix(TPM_group)

# Create row metadata from group names
row_metadata <- data.frame(
  group = rownames(TPM_group),
  stringsAsFactors = FALSE
)

# Get unique mapping per group
meta_group <- meta_df %>%
  dplyr::select(group, cell_line, cell_type, sex) %>%
  dplyr::distinct()

# Join metadata
row_metadata <- dplyr::left_join(
  row_metadata,
  meta_group,
  by = "group"
)

# Rename for clarity
row_metadata$lineage <- row_metadata$cell_line
row_metadata$timepoint <- row_metadata$cell_type

# Timepoint colors (manual)
time_colors <- c("D0" = "#92C8C6", "D04" = "#66808F", "D09" = "#354E5A", "D37" = "#172127")

# Row annotation
row_ha <- ComplexHeatmap::rowAnnotation(
  
  # Add timepoint
  timepoint = row_metadata$timepoint,
  
  # Add sex
  sex = row_metadata$sex,
  
  # Colors
  col = list(
    timepoint = time_colors,
    sex = sex_colors
  ),
  
  # Style annotation titles (THIS is where it belongs)
  annotation_name_gp = grid::gpar(fontsize = 8, fontface = "bold"),
  annotation_name_rot = 45
)

# Fixed symmetric limits for z-score
col_fun <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("purple", "black", "yellow")
)

# Open PDF device (high quality for publication)
grDevices::pdf("/home/allanca/neurodev_proj/images/lineage_TPM_htmap_lncRNA.pdf", width = 10, height = 3.5)

# Plot heatmap
ComplexHeatmap::Heatmap(
  
  # Input matrix
  TPM_group,
  
  # Legend
  name = "Z-score",
  
  # Color scale
  col = col_fun,
  
  # Row annotations
  left_annotation = row_ha,
  
  # Hide transcript names
  show_column_names = FALSE,
  
  # Smaller row labels
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 7),
  
  # Clustering
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  
  # Remove titles
  row_title = NULL,
  column_title = NULL,
  
  # Performance
  use_raster = TRUE
)

# Close device
grDevices::dev.off()


# 9. Variance partitioning -----------------------------------------------------
# Reading TPM dataframe
#TPM_df <- read.csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Reading RDS
se_tx <- readRDS("/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_tx_full.rds")

# Verifying
colnames(se_tx)

# Mirroring
y <- se_tx

# Scale inferential replicates
y <- fishpond::scaleInfReps(y)

# Filter low counts
y <- fishpond::labelKeep(y, minCount = 10, minN = 3)
y <- y[mcols(y)$keep,]

# Extract transcript TPMs from the SummarizedExperiment
count <- SummarizedExperiment::assay(
  y,
  "counts"
)

# Convert to dataframe
count_df <- as.data.frame(count)

# Add transcript IDs as first column
count_df <- count_df %>%
  tibble::rownames_to_column("transcript_id")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Adjusting dictionary
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(1,5) 

# Adjusting dictionary
txtogene_small_2 <- txtogene_vh48 %>%
  dplyr::select(5,6,8)

# Join TPMs with annotation
count_df <- count_df %>%
  dplyr::left_join(
    txtogene_small, by = "transcript_id"
  )

# Adjusting
count_df <- count_df %>%
  dplyr::select(-transcript_id) %>%
  tibble::column_to_rownames("transcript_name")

# Inspect
head(count_df)

# Reading metadata
meta_df <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv"
) |>
  dplyr::select(cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX"),
    day = factor(
      cell_type,
      levels = c("D0", "D04", "D09", "D37")
    ),
    sex = factor(sex),
    cell_line = factor(cell_line)
  ) |>
  dplyr::distinct()

# Adjusting batch
meta_df$batch <- factor(
  rep(c("C", "B", "A"), length.out = nrow(meta_df)),
  levels = c("A", "B", "C")
)

# Converting metadata to a data frame
meta_df <- as.data.frame(meta_df)

# Setting sample names as row names
rownames(meta_df) <- meta_df$names

# Checking that batch contains real experimental assignments
if (anyNA(meta_df$batch) || base::nlevels(meta_df$batch) < 2L) {
  stop("The batch column must contain at least two valid, actual batch levels.")
}

# Checking that all metadata variables required for modeling are present
if (anyNA(meta_df[, c("day", "sex", "cell_line", "batch")])) {
  stop("Missing values detected in day, sex, cell_line, or batch.")
}

# Checking for duplicated sample identifiers
if (base::anyDuplicated(rownames(meta_df)) > 0L) {
  stop("Duplicated sample identifiers detected in the metadata.")
}

# Checking whether expression samples are present in the metadata
if (!base::all(colnames(count_df) %in% rownames(meta_df))) {
  stop("Some expression-matrix sample names are missing from the metadata.")
}

# Reordering metadata to match the expression matrix exactly
meta_df <- meta_df[colnames(count_df), , drop = FALSE]

# Confirming that the sample order matches
stopifnot(base::identical(colnames(count_df), rownames(meta_df)))

# Creating a DGEList object from transcript counts
y <- edgeR::DGEList(counts = base::as.matrix(count_df))

# Calculating TMM normalization factors
y <- edgeR::calcNormFactors(y)

# Defining the first model: differentiation day, sex, their interaction, and batch
form_sex <- ~ day * sex + batch

# Creating the fixed-effects design matrix for voom
design_sex <- stats::model.matrix(form_sex, data = meta_df)

# Checking that the first design matrix is full rank
if (base::qr(design_sex)$rank < ncol(design_sex)) {
  stop("The day-by-sex design matrix is rank deficient; check confounding among variables.")
}

# Estimating precision weights for the first model
vobj_sex <- limma::voom(y, design = design_sex, plot = FALSE)

# Registering a parallel backend for the first model
bp_sex <- BiocParallel::SnowParam(workers = 8)

# Estimating transcript-level variance fractions for the first model
varPart_sex <- variancePartition::fitExtractVarPartModel(
  vobj_sex,
  form_sex,
  meta_df,
  BPPARAM = bp_sex
)

# Sorting variance components by their median contribution
varPart_sex_sorted <- variancePartition::sortCols(varPart_sex)

# Saving the first model's variance-partition results with transcript identifiers
varPart_sex_df <- tibble::rownames_to_column(
  base::as.data.frame(varPart_sex),
  var = "transcript_name"
)

# Adding transcript annotations to the first model's results
varPart_sex_df <- varPart_sex_df |>
  dplyr::left_join(txtogene_small_2, by = "transcript_name")

# Writing the first model's results to CSV
utils::write.csv(
  varPart_sex_df,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/variance_part_sex_day.csv",
  row.names = FALSE
)

# Drawing the first model's variance-partition plot
print(variancePartition::plotVarPart(varPart_sex_sorted))

# Defining the second model: differentiation day, cell line, their interaction, and batch
form_cell_line <- ~ day * cell_line + batch

# Creating the fixed-effects design matrix for voom
design_cell_line <- stats::model.matrix(form_cell_line, data = meta_df)

# Checking that the second design matrix is full rank
if (base::qr(design_cell_line)$rank < ncol(design_cell_line)) {
  stop("The day-by-cell-line design matrix is rank deficient; check confounding among variables.")
}

# Estimating precision weights for the second model
vobj_cell_line <- limma::voom(y, design = design_cell_line, plot = FALSE)

# Registering a parallel backend for the second model
bp_cell_line <- BiocParallel::SnowParam(workers = 8)

# Estimating transcript-level variance fractions for the second model
varPart_cell_line <- variancePartition::fitExtractVarPartModel(
  vobj_cell_line,
  form_cell_line,
  meta_df,
  BPPARAM = bp_cell_line
)

# Sorting variance components by their median contribution
varPart_cell_line_sorted <- variancePartition::sortCols(varPart_cell_line)

# Saving the second model's variance-partition results with transcript identifiers
varPart_cell_line_df <- tibble::rownames_to_column(
  base::as.data.frame(varPart_cell_line),
  var = "transcript_name"
)

# Adding transcript annotations to the second model's results
varPart_cell_line_df <- varPart_cell_line_df |>
  dplyr::left_join(txtogene_small_2, by = "transcript_name")

# Writing the second model's results to CSV
utils::write.csv(
  varPart_cell_line_df,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/variance_part_cell_line_day.csv",
  row.names = FALSE
)

# Drawing the second model's variance-partition plot
print(variancePartition::plotVarPart(varPart_cell_line_sorted))

# Summarizing the first model's variance fractions
summary(varPart_sex)

# Summarizing the second model's variance fractions
summary(varPart_cell_line)


# 10. VarPart violin plot ------------------------------------------------------
# Converting both variance-partition results to data frames
varPart_sex_df <- base::as.data.frame(varPart_sex)
varPart_cell_line_df <- base::as.data.frame(varPart_cell_line)

# Adding transcript identifiers to the first model
varPart_sex_df <- tibble::rownames_to_column(
  varPart_sex_df,
  var = "transcript_name"
)

# Adding transcript identifiers to the second model
varPart_cell_line_df <- tibble::rownames_to_column(
  varPart_cell_line_df,
  var = "transcript_name"
)

# Converting the first model to long format
varPart_sex_long <- varPart_sex_df |>
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "source",
    values_to = "variance_fraction"
  ) |>
  dplyr::mutate(
    model = "Sex and differentiation day",
    variance_percent = variance_fraction * 100
  )

# Converting the second model to long format
varPart_cell_line_long <- varPart_cell_line_df |>
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "source",
    values_to = "variance_fraction"
  ) |>
  dplyr::mutate(
    model = "Cell line and differentiation day",
    variance_percent = variance_fraction * 100
  )

# Combining both models and excluding residual variance
varPart_long <- dplyr::bind_rows(
  varPart_sex_long,
  varPart_cell_line_long
) |>
  dplyr::filter(
    source != "Residuals",
    base::is.finite(variance_percent)
  ) |>
  dplyr::mutate(
    source = dplyr::recode(
      source,
      "day" = "Differentiation day",
      "sex" = "Sex",
      "batch" = "Batch",
      "cell_line" = "Cell line",
      "day:sex" = "Day × sex",
      "sex:day" = "Day × sex",
      "day:cell_line" = "Day × cell line",
      "cell_line:day" = "Day × cell line"
    )
  )

# Defining the order of variance sources
varPart_long <- varPart_long |>
  dplyr::mutate(
    source = factor(
      source,
      levels = c(
        "Batch",
        "Sex",
        "Cell line",
        "Differentiation day",
        "Day × sex",
        "Day × cell line"
      )
    ),
    model = factor(
      model,
      levels = c(
        "Sex and differentiation day",
        "Cell line and differentiation day"
      )
    )
  )

# Calculating the mean variance explained for each source and model
varPart_means <- varPart_long |>
  dplyr::group_by(model, source) |>
  dplyr::summarise(
    mean_percent = base::mean(variance_percent, na.rm = TRUE),
    .groups = "drop"
  )

# Creating vertical violin plots with embedded box plots
p_varPart <- ggplot2::ggplot(
  varPart_long,
  ggplot2::aes(
    x = source,
    y = variance_percent
  )
) +
  ggplot2::geom_violin(
    fill = "#9BBACB",
    color = "#477998",
    linewidth = 0.4,
    scale = "width",
    trim = TRUE,
    na.rm = TRUE
  ) +
  ggplot2::geom_boxplot(
    width = 0.15,
    fill = "white",
    color = "black",
    linewidth = 0.35,
    outlier.shape = NA,
    na.rm = TRUE
  ) +
  ggplot2::geom_text(
    data = varPart_means,
    ggplot2::aes(
      x = source,
      y = mean_percent,
      label = base::sprintf("%.1f%%", mean_percent)
    ),
    inherit.aes = FALSE,
    vjust = -8,
    size = 3.2
  ) +
  ggplot2::facet_grid(
    cols = ggplot2::vars(model),
    scales = "free_x",
    space = "free_x"
  ) +
  ggplot2::scale_y_continuous(
    name = "Variance explained (%)",
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    expand = ggplot2::expansion(mult = c(0, 0.08))
  ) +
  ggplot2::labs(
    x = NULL
  ) +
  ggplot2::theme_classic(
    base_size = 12
  ) +
  ggplot2::theme(
    strip.text = ggplot2::element_text(
      face = "bold",
      color = "black"
    ),
    strip.background = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      color = "black",
      angle = 35,
      hjust = 1
    ),
    axis.text.y = ggplot2::element_text(
      color = "black"
    ),
    axis.title.y = ggplot2::element_text(
      face = "bold"
    ),
    panel.spacing.x = grid::unit(1.2, "lines")
  )

# Displaying the combined plot
print(p_varPart)

# Saving the combined plot as a PDF
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/variance_violin.pdf",
  plot = p_varPart,
  width = 5,
  height = 3
)
