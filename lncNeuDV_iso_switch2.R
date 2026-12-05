# remotes::install_github("luciorq/isoformic")
# BiocManager::install("fishpond")
# BiocManager::install("tximport")
# BiocManager::install("tximeta")
# BiocManager::install("DESeq2")
# install.packages("tidyverse", dependencies = TRUE)
# remove.packages(c("stringi","stringr"))
# install.packages("stringi",
#                  type = "source",
#                  configure.args = "--disable-pkg-config")
# install.packages("stringr")
# install.packages("remotes")
# install.packages("BiocManager")
# install.packages("VennDiagram")
# install.packages("pheatmap")
# install.packages("ggh4x")
# install.packages("ggalluvial")

library(ComplexHeatmap)
library(isoformic)
library(tidyverse)
library(tximport)
library(stringr)
library(fs)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(DESeq2)
library(tximeta)
library(fishpond)
library(cowplot)
library(tibble)
library(SummarizedExperiment)
library(S4Vectors)
library(circlize)
library(grid)
library(ggh4x)
library(ggVennDiagram)
library(gridExtra)
library(ggalluvial)
library(rtracklayer)


# 1. Upload data ---------------------------------------------------------------
# Uploading DET df
DET_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Filtering
DET_filtered <- DET_full %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(abs(log2FC) > 2) #%>%
#  dplyr::filter(!comparison %in% c("D09_D37", "D04_D09"))

# TPM table
TPM_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Adjusting
TPM_full <- column_to_rownames(TPM_full, "...1")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Removing cols
txtogene_merge <- txtogene_vh48 %>%
  dplyr::select(5, 7)

# Merging
DET_filtered <- dplyr::left_join(
  DET_filtered,
  txtogene_merge,
  by = "transcript_name"
)

# Removing cols
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 6)

# Removing cols
tx_biotype <- txtogene_vh48 %>%
  dplyr::select(5, 8)


# 2. Isoform usage and switching ---------------------------------------------
# Convert TPM matrix to long format
TPM_long <- TPM_full %>%
  base::as.data.frame() %>%
  tibble::rownames_to_column(var = "transcript_name") %>%
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "sample",
    values_to = "TPM"
  )

# Extract stage from sample name
TPM_long <- TPM_long %>%
  dplyr::mutate(
    stage = stringr::str_extract(sample, "^[^_]+")
  )

# Add gene_name
TPM_long <- TPM_long %>%
  dplyr::left_join(
    txtogene_small,
    by = "transcript_name"
  )

# Keep only genes that have DET transcripts (important constraint)
genes_with_DET <- unique(DET_filtered$gene_name)

TPM_long <- TPM_long %>%
  dplyr::filter(gene_name %in% genes_with_DET)

# Remove genes with single isoform (no switching possible)
TPM_long <- TPM_long %>%
  dplyr::group_by(gene_name) %>%
  dplyr::filter(dplyr::n_distinct(transcript_name) > 1) %>%
  dplyr::ungroup()

# Compute isoform fractions per gene per sample
TPM_long <- TPM_long %>%
  dplyr::group_by(gene_name, sample) %>%
  dplyr::mutate(
    total_TPM = sum(TPM),
    isoform_fraction = dplyr::if_else(
      total_TPM > 0,
      TPM / total_TPM,
      NA_real_
    )
  ) %>%
  dplyr::ungroup()

# Remove undefined cases
TPM_long <- TPM_long %>%
  dplyr::filter(!is.na(isoform_fraction))

# Compute mean isoform fraction per stage
dominant_iso_all <- TPM_long %>%
  dplyr::group_by(gene_name, stage, transcript_name) %>%
  dplyr::summarise(
    mean_fraction = mean(isoform_fraction, na.rm = TRUE),
    .groups = "drop"
  )

# Define tolerance for tie detection
tol <- 1e-6

# Identify dominant isoform and remove ties (ambiguous dominance)
dominant_iso <- dominant_iso_all %>%
  dplyr::group_by(gene_name, stage) %>%
  dplyr::mutate(
    max_fraction = max(mean_fraction, na.rm = TRUE),
    is_top = abs(mean_fraction - max_fraction) < tol,
    n_top = sum(is_top)
  ) %>%
  dplyr::filter(is_top, n_top == 1) %>%   # keep only unique dominant isoform
  dplyr::select(gene_name, stage, transcript_name, mean_fraction) %>%
  dplyr::rename(dominant_iso = transcript_name) %>%
  dplyr::ungroup()

# Order stages manually
stage_levels <- c("D0", "D04", "D09", "D37")

dominant_iso$stage <- factor(dominant_iso$stage, levels = stage_levels)

# Detect switches (only valid + consecutive transitions)
iso_switch <- dominant_iso %>%
  dplyr::arrange(gene_name, stage) %>%
  dplyr::group_by(gene_name) %>%
  dplyr::mutate(
    prev_iso = lag(dominant_iso),
    prev_stage = lag(stage),
    
    # numeric index of stages
    stage_idx = as.integer(stage),
    prev_stage_idx = lag(stage_idx)
  ) %>%
  dplyr::filter(
    !is.na(prev_iso),                          # valid previous
    prev_iso != dominant_iso,                  # real switch
    (stage_idx - prev_stage_idx) == 1          # consecutive stages only
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-stage_idx, -prev_stage_idx)

# View switches
print(iso_switch)


# 3. Statistical testing of isoform usage --------------------------------------
# Apply Kruskal-Wallis test per gene (robust version using group_map)
isoform_tests <- TPM_long %>%
  dplyr::group_by(gene_name) %>%
  dplyr::group_map(~ {
    
    df <- .x
    gene <- .y$gene_name
    
    # Skip genes with <2 isoforms
    if (dplyr::n_distinct(df$transcript_name) < 2) {
      return(tibble::tibble(
        gene_name = gene,
        p_value = NA_real_
      ))
    }
    
    # Run test safely
    test <- tryCatch(
      kruskal.test(isoform_fraction ~ stage, data = df),
      error = function(e) NULL
    )
    
    if (is.null(test)) {
      return(tibble::tibble(
        gene_name = gene,
        p_value = NA_real_
      ))
    }
    
    # Return result
    tibble::tibble(
      gene_name = gene,
      p_value = test$p.value
    )
    
  }) %>%
  dplyr::bind_rows()

# Cleanup
isoform_tests <- isoform_tests %>%
  dplyr::filter(!is.na(p_value))

# Adjust p-values (FDR)
isoform_tests <- isoform_tests %>%
  dplyr::mutate(
    padj = p.adjust(p_value, method = "BH")
  )

# Filter significant genes (isoform usage changes across stages)
isoform_tests_sig <- isoform_tests %>%
  dplyr::filter(padj < 0.05)

# View results
print(isoform_tests_sig)

# Identify dominant isoform per sample
dominant_per_sample <- TPM_long %>%
  dplyr::group_by(gene_name, stage, sample) %>%
  dplyr::slice_max(TPM, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(gene_name, stage, sample, transcript_name) %>%
  dplyr::rename(dominant_iso = transcript_name)

# Merge dominant isoform info back to TPM_long
wilcox_df <- TPM_long %>%
  dplyr::left_join(
    dominant_per_sample,
    by = c("gene_name", "stage", "sample")
  ) %>%
  dplyr::mutate(
    is_dominant = transcript_name == dominant_iso
  )

# Apply Wilcoxon test per gene per stage (robust version)
wilcox_results <- wilcox_df %>%
  dplyr::group_by(gene_name, stage) %>%
  dplyr::group_map(~ {
    
    df <- .x
    gene <- .y$gene_name
    stg  <- .y$stage
    
    # Require both dominant and non-dominant groups
    if (length(unique(df$is_dominant)) < 2) {
      return(tibble::tibble(
        gene_name = gene,
        stage = stg,
        p_value = NA_real_
      ))
    }
    
    # Run Wilcoxon test safely
    test <- tryCatch(
      wilcox.test(TPM ~ is_dominant, data = df),
      error = function(e) NULL
    )
    
    if (is.null(test)) {
      return(tibble::tibble(
        gene_name = gene,
        stage = stg,
        p_value = NA_real_
      ))
    }
    
    # Return result
    tibble::tibble(
      gene_name = gene,
      stage = stg,
      p_value = test$p.value
    )
    
  }) %>%
  dplyr::bind_rows() %>%
  dplyr::mutate(
    padj = p.adjust(p_value, method = "BH")
  )

# Filter significant dominance cases
wilcox_sig <- wilcox_results %>%
  dplyr::filter(padj < 0.05)

# View results
print(wilcox_sig)

# Genes with significant isoform usage change (Kruskal)
sig_genes_usage <- isoform_tests_sig$gene_name

# Genes with significant dominance (Wilcoxon)
sig_genes_dominance <- unique(wilcox_sig$gene_name)

# Genes with DET transcripts
genes_with_DET <- unique(DET_filtered$gene_name)

# Final high-confidence genes (all criteria)
validated_switch_genes <- Reduce(
  intersect,
  list(sig_genes_usage, sig_genes_dominance, genes_with_DET)
)

# Filter iso_switch for validated genes
iso_switch_validated <- iso_switch %>%
  dplyr::filter(gene_name %in% validated_switch_genes)

# View final high-confidence switches
print(iso_switch_validated)


# 4. Retrieving gene_type ------------------------------------------------------
# Removing cols
txtogene_biotype <- txtogene_vh48 %>%
  dplyr::select(6, 8) %>%
  distinct()

# Removing duplicates
txtogene_biotype <- txtogene_biotype %>%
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
txtogene_biotype %>%
  dplyr::count(gene_name) %>%
  dplyr::filter(n > 1)

# Adjusting col name
txtogene_biotype <- txtogene_biotype %>% 
  dplyr::rename("gene_type" = "transcript_type")


# 5. Adjusting resulting df ----------------------------------------------------
# Create transition column
iso_switch_validated <- iso_switch_validated %>%
  dplyr::mutate(
    transition = paste0(as.character(prev_stage), "_", as.character(stage))
  )

# Adjusting col name
iso_switch_validated <- iso_switch_validated %>% 
  dplyr::rename("transcript_name" = "dominant_iso")

# Merging tx biotype
iso_switch_full <- dplyr::left_join(
  iso_switch_validated,
  tx_biotype,
  by = "transcript_name"
)

# Merging gene biotype
iso_switch_full <- dplyr::left_join(
  iso_switch_full,
  txtogene_biotype,
  by = "gene_name"
)

# Compute mean isoform_fraction per transcript per stage
mean_isoform_fraction <- TPM_long %>%
  dplyr::group_by(transcript_name, stage) %>%
  dplyr::summarise(
    mean_fraction = mean(isoform_fraction, na.rm = TRUE),
    .groups = "drop"
  )

# Convert to wide format (one column per stage)
mean_isoform_fraction_wide <- mean_isoform_fraction %>%
  tidyr::pivot_wider(
    names_from = stage,
    values_from = mean_fraction,
    names_glue = "{stage}_mean_fraction"
  )

# Join back to iso_switch_full
iso_switch_full <- iso_switch_full %>%
  dplyr::left_join(
    mean_isoform_fraction_wide,
    by = "transcript_name"
  )


# 6. Switch in each gene (upset) -----------------------------------------------
# Prepare dataframe (unique gene per transition)
df_upset <- iso_switch_full %>%
  dplyr::select(gene_name, transition, gene_type) %>%
  dplyr::distinct()

# Create list of gene sets per transition
transition_sets <- df_upset %>%
  dplyr::group_by(transition) %>%
  dplyr::summarise(genes = list(unique(gene_name)), .groups = "drop") %>%
  tibble::deframe()

# Build reference combination matrix
ref_mat <- ComplexHeatmap::make_comb_mat(transition_sets)

# Extract combination names
comb_names <- ComplexHeatmap::comb_name(ref_mat)

# Function to compute counts per gene_type
get_gene_type_counts <- function(type) {
  
  # Filter by gene_type
  df_type <- df_upset %>%
    dplyr::filter(gene_type == type)
  
  # Build sets
  sets <- df_type %>%
    dplyr::group_by(transition) %>%
    dplyr::summarise(genes = list(unique(gene_name)), .groups = "drop") %>%
    tibble::deframe()
  
  # Build combination matrix
  comb <- ComplexHeatmap::make_comb_mat(sets)
  
  # Extract sizes aligned to reference
  vec <- ComplexHeatmap::comb_size(comb)[comb_names]
  
  # Replace NA with 0
  vec[is.na(vec)] <- 0
  
  return(vec)
}

# Compute counts per gene type
lnc_vec <- get_gene_type_counts("lncRNA")
pc_vec  <- get_gene_type_counts("protein_coding")

# Build top annotation (two rows, NOT stacked)
top_ha <- HeatmapAnnotation(
  
  lncRNA = anno_barplot(
    lnc_vec,
    gp = gpar(fill = "#41521F"),
    height = unit(2.5, "cm"),
    border = FALSE
  ),
  
  protein_coding = anno_barplot(
    pc_vec,
    gp = gpar(fill = "#04F06A"),
    height = unit(2.5, "cm"),
    border = FALSE
  ),
  
  gap = unit(2, "mm"),
  annotation_name_side = "left",
  annotation_name_rot = 0
)

# Build UpSet plot
upset_final <- UpSet(
  
  ref_mat,
  
  top_annotation = top_ha,
  
  comb_col = "black",
  
  comb_order = order(ComplexHeatmap::comb_size(ref_mat), decreasing = TRUE),
  
  left_annotation = upset_left_annotation(
    ref_mat,
    width = unit(1.5, "cm")
  )
)

# Save plot
pdf("/home/allanca/neurodev_proj/images/iso_switch_upset.pdf",
    width = 3.8,
    height = 3.3)

draw(upset_final)

dev.off()


# 7. Switch patterns definition ------------------------------------------------
# Summarise number and identity of transitions per gene
gene_transition_df <- iso_switch_full %>%
  dplyr::group_by(gene_name) %>%
  dplyr::summarise(n_transitions = dplyr::n(), 
                   transitions = list(sort(unique(transition))), 
                   transition_combo = paste(sort(unique(transition)), 
                                            collapse = "and"), .groups = "drop")

# Merge gene-level transition information back to main dataframe
iso_switch_annotated <- iso_switch_full %>% 
  dplyr::left_join(gene_transition_df, by = "gene_name")

# Split dataframe into list by transition combinations
transition_combo_list <- iso_switch_annotated %>% 
  split(.$transition_combo)

# Filtering
DET_filtered <- DET_full %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(abs(log2FC) > 2) %>%
  dplyr::filter(!comparison %in% c("D0_D37", "D0_D09"))

# Remove the transitions column
iso_switch_final <- iso_switch_annotated %>%
  dplyr::select(-transitions)

# Count unique gene_name per transition_combo
transition_combo_counts <- iso_switch_final %>%
  dplyr::group_by(
    transition_combo,
    gene_type
  ) %>%
  dplyr::summarise(
    n_genes = dplyr::n_distinct(gene_name),
    .groups = "drop"
  ) %>%
  dplyr::arrange(
    transition_combo,
    dplyr::desc(n_genes)
  )

# Count gene and type
gene_type_counts <- iso_switch_annotated %>%
  dplyr::group_by(
    gene_type
  ) %>%
  dplyr::summarise(
    n_genes = dplyr::n_distinct(gene_name),
    .groups = "drop"
  ) %>%
  dplyr::arrange(
    dplyr::desc(n_genes)
  )

# Print results
transition_combo_counts
gene_type_counts

# Saving df
write.csv(
  iso_switch_final,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/iso_switch_df.csv",
  row.names = FALSE
)


# 8. Line plots ----------------------------------------------------------------
# Create a named list to store processed dataframes
plot_df_list <- list()

# Loop over each transition combination dataframe
plot_df_list <- lapply(names(transition_combo_list), function(combo_name) {
  
  # Extract current dataframe
  df <- transition_combo_list[[combo_name]]
  
  # Get DET information
  DET_sub <- DET_filtered %>%
    dplyr::select(
      transcript_name,
      comparison,
      log2FC
    )
  
  # Define transition order
  df <- df %>%
    dplyr::mutate(
      transition_order = match(
        transition,
        c("D0_D04", "D04_D09", "D09_D37")
      )
    )
  
  # Merge DET information
  df <- df %>%
    dplyr::left_join(
      DET_sub,
      by = c(
        "transcript_name" = "transcript_name",
        "transition" = "comparison"
      )
    )
  
  # Define upregulated transcripts
  df <- df %>%
    dplyr::mutate(
      is_up = !is.na(log2FC) & log2FC > 0
    )
  
  # Define default aesthetics
  df <- df %>%
    dplyr::mutate(
      line_color = "gray70",
      line_alpha = 0.2
    )
  
  # Apply colors to dominant upregulated isoforms
  df <- df %>%
    dplyr::mutate(
      line_color = dplyr::case_when(
        
        # First switch
        is_up & transition_order == 1 ~ "#D73027",
        
        # Second switch
        is_up & transition_order == 2 ~ "#8A1F19",
        
        # Third switch
        is_up & transition_order == 3 ~ "#561310",
        
        # Others
        TRUE ~ line_color
      ),
      
      line_alpha = ifelse(
        is_up,
        1,
        line_alpha
      )
    )
  
  # Convert stage fractions to long format
  df_long <- df %>%
    tidyr::pivot_longer(
      cols = c(
        D0_mean_fraction,
        D04_mean_fraction,
        D09_mean_fraction,
        D37_mean_fraction
      ),
      names_to = "stage_plot",
      values_to = "fraction_plot"
    ) %>%
    dplyr::mutate(
      stage_plot = stringr::str_remove(
        stage_plot,
        "_mean_fraction"
      )
    )
  
  # Define stage order
  df_long$stage_plot <- factor(
    df_long$stage_plot,
    levels = c("D0", "D04", "D09", "D37")
  )
  
  # Store facet identity
  df_long$transition_combo <- combo_name
  
  # Return processed dataframe
  return(df_long)
})

# Name dataframe list
names(plot_df_list) <- names(transition_combo_list)

# Merge all dataframes
plot_df <- dplyr::bind_rows(plot_df_list)

# Define facet order
facet_order <- c(
  "D0_D04",
  "D04_D09",
  "D09_D37",
  "D0_D04andD04_D09",
  "D04_D09andD09_D37",
  "D0_D04andD09_D37",
  "D0_D04andD04_D09andD09_D37"
)

# Define readable facet labels
facet_labels <- c(
  "D0_D04" = "1st phase",
  "D04_D09" = "2nd phase",
  "D09_D37" = "3rd phase",
  "D0_D04andD04_D09" = "1st and 2nd phases",
  "D04_D09andD09_D37" = "2nd and 3rd phases",
  "D0_D04andD09_D37" = "1st and 3rd phases",
  "D0_D04andD04_D09andD09_D37" = "1st, 2nd and 3rd phases"
)

# Apply facet order
plot_df$transition_combo <- factor(
  plot_df$transition_combo,
  levels = facet_order
)

# Create legend labels
plot_df <- plot_df %>%
  dplyr::mutate(
    color_group = dplyr::case_when(
      line_color == "#D73027" ~ "Switch in 1st phase",
      line_color == "#8A1F19" ~ "Switch in 2nd phase",
      line_color == "#561310" ~ "Switch in 3rd phase",
      TRUE ~ "No significant upregulation"
    )
  )

# Create faceted plot
p_transition <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x = stage_plot,
    y = fraction_plot,
    group = interaction(gene_name, transcript_name)
  )
) +
  
  # Add trajectories
  ggplot2::geom_line(
    ggplot2::aes(
      color = color_group,
      alpha = line_alpha
    ),
    linewidth = 0.8
  ) +
  
  # Define colors manually
  ggplot2::scale_color_manual(
    values = c(
      "Switch in 1st phase" = "#D73027",
      "Switch in 2nd phase" = "#8A1F19",
      "Switch in 3rd phase" = "#561310",
      "No significant upregulation" = "gray70"
    ),
    name = "Isoform switch"
  ) +
  
  # Keep provided alpha
  ggplot2::scale_alpha_identity() +
  
  # Facet panels
  ggplot2::facet_wrap(
    ~ transition_combo,
    ncol = 4,
    labeller = ggplot2::labeller(
      transition_combo = facet_labels
    )
  ) +
  
  # Labels
  ggplot2::labs(
    x = "Differentiation stage",
    y = "Mean isoform fraction"
  ) +
  
  # Y axis limits
  ggplot2::ylim(0, 1) +
  
  # Theme
  ggplot2::theme_classic() +
  
  # Theme adjustments
  ggplot2::theme(
    
    # Facet text
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    
    # X axis text
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1
    ),
    
    # Legend position
    legend.position = "bottom",
    
    # Legend title
    legend.title = ggplot2::element_text(
      face = "bold"
    )
  )

# View plot
print(p_transition)

# Save plot
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/iso_switch_trajectories.pdf",
  plot = p_transition,
  width = 8,
  height = 3.3
)


# 8.1 Barplots of dominant isoform activation -------------------------------
# Retrieve one row per switched dominant isoform
bar_df <- iso_switch_annotated %>%
  
  # Keep relevant columns
  dplyr::select(
    gene_name,
    transcript_name,
    transition,
    transition_combo,
    gene_type
  ) %>%
  
  # Remove duplicated events
  dplyr::distinct()

# Retrieve DET information
DET_status <- DET_filtered %>%
  
  # Keep relevant columns
  dplyr::select(
    transcript_name,
    comparison,
    log2FC
  ) %>%
  
  # Define upregulation
  dplyr::mutate(
    DET_status = dplyr::case_when(
      !is.na(log2FC) & log2FC > 0 ~ "Upregulated DET",
      TRUE ~ "Not upregulated"
    )
  )

# Merge DET status
bar_df <- bar_df %>%
  dplyr::left_join(
    DET_status,
    by = c(
      "transcript_name",
      "transition" = "comparison"
    )
  )

# Replace NA as not upregulated
bar_df <- bar_df %>%
  dplyr::mutate(
    DET_status = tidyr::replace_na(
      DET_status,
      "Not upregulated"
    )
  )

# Keep only desired gene types
bar_df <- bar_df %>%
  dplyr::filter(
    gene_type %in% c(
      "lncRNA",
      "protein_coding"
    )
  )

# Count transcripts
bar_counts <- bar_df %>%
  dplyr::group_by(
    transition_combo,
    gene_type,
    DET_status
  ) %>%
  dplyr::summarise(
    n = dplyr::n(),
    .groups = "drop"
  )

# Apply same facet order
bar_counts$transition_combo <- factor(
  bar_counts$transition_combo,
  levels = facet_order
)

# Define gene type order
bar_counts$gene_type <- factor(
  bar_counts$gene_type,
  levels = c(
    "lncRNA",
    "protein_coding"
  )
)

# Create label dataframe
label_df <- bar_counts %>%
  
  # Convert to wide format
  tidyr::pivot_wider(
    names_from = DET_status,
    values_from = n,
    values_fill = 0
  ) %>%
  
  # Create labels
  dplyr::mutate(
    label = paste0(
      `Upregulated DET`,
      "/",
      `Not upregulated`
    ),
    
    # Total bar size
    total = `Upregulated DET` + `Not upregulated`
  )

# Compute maximum stacked bar size
max_total <- max(label_df$total)

# Expand x-axis by 10%
x_limit <- max_total * 1.30

# Create stacked barplot
p_bar_switch <- ggplot2::ggplot(
  bar_counts,
  ggplot2::aes(
    x = n,
    y = gene_type,
    fill = DET_status
  )
) +
  
  ggplot2::geom_bar(
    stat = "identity",
    width = 0.75,
    color = "black"
  ) +
  
  # Labels
  ggplot2::geom_text(
    data = label_df,
    ggplot2::aes(
      x = total + 40,
      y = gene_type,
      label = label
    ),
    inherit.aes = FALSE,
    size = 3,
    fontface = "bold"
  ) +
  
  # Facets vertically
  ggplot2::facet_wrap(
    ~ transition_combo,
    ncol = 1,
    labeller = ggplot2::labeller(
      transition_combo = facet_labels
    )
  ) +
  
  # Colors
  ggplot2::scale_fill_manual(
    values = c(
      "Upregulated DET" = "#d73027",
      "Not upregulated" = "gray80"
    ),
    name = "Dominant isoform status"
  ) +
  
  # Labels
  ggplot2::labs(
    x = "Number of switched transcripts",
    y = NULL
  ) +
  
  ggplot2::scale_x_continuous(
    limits = c(0, x_limit),
    expand = c(0, 0)
  ) +
  
  # Theme
  ggplot2::theme_classic() +
  
  # Theme adjustments
  ggplot2::theme(
    
    # Facet text
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    
    # Axis text
    axis.text.y = ggplot2::element_text(
      face = "bold"
    ),
    
    # Legend
    legend.position = "right",
    
    # Legend title
    legend.title = ggplot2::element_text(
      face = "bold"
    ),
    
    # Reduce spacing
    panel.spacing = unit(0.6, "lines")
  )

# View plot
print(p_bar_switch)

# Save plot
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/iso_switch_barplot_DET.pdf",
  plot = p_bar_switch,
  width = 5.5,
  height = 6
)


# 9. Dominant isoform biotype transitions in protein-coding genes ----------------
# Biotypes (order = row/column order in the heatmaps) and abbreviations
biotype_labels <- c(
  "protein_coding"                 = "PC",
  "retained_intron"                = "RI",
  "protein_coding_CDS_not_defined" = "noCDS",
  "nonsense_mediated_decay"        = "NMD"
)
biotype_levels <- names(biotype_labels)

# Stages and comparisons to show (add c("D0", "D37") for an overall panel)
stage_levels <- c("D0", "D04", "D09", "D37")
step_pairs <- list(
  c("D0",  "D04"),
  c("D04", "D09"),
  c("D09", "D37")
)

# Dominant isoform of each protein-coding gene at each stage
pc_switch <- iso_switch_full %>%
  dplyr::filter(gene_type == "protein_coding") %>%
  dplyr::select(gene_name, stage, dominant_iso = transcript_name, prev_iso)

dominant_reconstructed <- tidyr::expand_grid(
  gene_name = unique(pc_switch$gene_name),
  stage     = factor(stage_levels, levels = stage_levels)
) %>%
  dplyr::left_join(pc_switch, by = c("gene_name", "stage")) %>%
  dplyr::group_by(gene_name) %>%
  dplyr::arrange(stage, .by_group = TRUE) %>%
  dplyr::mutate(
    # D0 without a switch event: use the first previous isoform detected
    dominant_iso = dplyr::case_when(
      stage == "D0" & is.na(dominant_iso) &
        any(!is.na(prev_iso)) ~ dplyr::first(stats::na.omit(prev_iso)),
      TRUE ~ dominant_iso
    )
  ) %>%
  # Propagate the dominant isoform forward, one row per gene/stage
  tidyr::fill(dominant_iso, .direction = "down") %>%
  dplyr::distinct(gene_name, stage, .keep_all = TRUE) %>%
  dplyr::ungroup() %>%
  # Add biotype; keep only the biotypes shown (this removes NSD)
  dplyr::left_join(tx_biotype, by = c("dominant_iso" = "transcript_name")) %>%
  dplyr::filter(transcript_type %in% biotype_levels)

# Transition counts per step
trans_wide <- dominant_reconstructed %>%
  tidyr::pivot_wider(
    id_cols     = gene_name,
    names_from  = stage,
    values_from = transcript_type
  )

trans_long <- dplyr::bind_rows(
  lapply(step_pairs, function(p) {
    tibble::tibble(
      gene_name = trans_wide$gene_name,
      step      = paste0(p[1], " \u2192 ", p[2]),
      from_type = as.character(trans_wide[[p[1]]]),
      to_type   = as.character(trans_wide[[p[2]]])
    )
  })
) %>%
  dplyr::mutate(step = factor(step, levels = unique(step)))

# Genes with a missing (or NSD) biotype in either stage of a step are dropped
n_dropped <- sum(is.na(trans_long$from_type) | is.na(trans_long$to_type))
message(n_dropped, " gene-step pairs dropped (missing biotype in one of the stages)")

trans_counts <- trans_long %>%
  dplyr::filter(!is.na(from_type), !is.na(to_type)) %>%
  dplyr::count(step, from_type, to_type, name = "n") %>%
  tidyr::complete(
    step,
    from_type = biotype_levels,
    to_type   = biotype_levels,
    fill      = list(n = 0)
  ) %>%
  dplyr::group_by(step, from_type) %>%
  dplyr::mutate(
    row_total = sum(n),
    pct       = dplyr::if_else(row_total > 0, 100 * n / row_total, NA_real_)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    from_type = factor(from_type, levels = biotype_levels),
    to_type   = factor(to_type,   levels = biotype_levels),
    is_diag   = from_type == to_type,
    label     = dplyr::if_else(n > 0, formatC(n, format = "d", big.mark = ","), ""),
    text_col  = dplyr::if_else(!is.na(pct) & pct > 30, "white", "black")
  )

# Plot
p_transition <- ggplot2::ggplot(
  trans_counts,
  ggplot2::aes(x = to_type, y = from_type, fill = pct)
) +
  ggplot2::geom_tile(color = "white", linewidth = 0.6) +
  
  # Outline the diagonal (= same dominant biotype, no change)
  ggplot2::geom_tile(
    data      = dplyr::filter(trans_counts, is_diag),
    fill      = NA,
    color     = "black",
    linewidth = 0.9
  ) +
  
  # Gene counts inside tiles
  ggplot2::geom_text(
    ggplot2::aes(label = label, color = text_col),
    fontface = "bold",
    size     = 3.4
  ) +
  ggplot2::scale_color_identity() +
  
  # sqrt scale keeps rare transitions visible next to PC -> PC
  ggplot2::scale_fill_viridis_c(
    option    = "mako",
    direction = -1,
    transform = "sqrt",
    limits    = c(0, 100),
    breaks    = c(0, 1, 5, 10, 25, 50, 100),
    labels    = function(x) paste0(x, "%"),
    na.value  = "grey92",
    name      = "% of genes\n(row-normalized)"
  ) +
  ggplot2::scale_x_discrete(
    limits = biotype_levels,
    labels = function(x) unname(biotype_labels[x])
  ) +
  ggplot2::scale_y_discrete(
    limits = rev(biotype_levels),
    labels = function(x) unname(biotype_labels[x])
  ) +
  
  # Panels stacked vertically, x-axis labels repeated on every panel
  ggplot2::facet_wrap(~ step, ncol = 1, axes = "all_x") +
  ggplot2::coord_fixed() +
  ggplot2::labs(
    x = "Dominant isoform biotype at the later stage",
    y = "Dominant isoform biotype at the earlier stage"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid   = ggplot2::element_blank(),
    strip.text   = ggplot2::element_text(face = "bold", size = 12, hjust = 0),
    axis.text    = ggplot2::element_text(face = "bold"),
    axis.title   = ggplot2::element_text(face = "bold"),
    legend.title = ggplot2::element_text(face = "bold")
  )

print(p_transition)

# Save figure and the underlying table (useful as a supplementary table)
ggplot2::ggsave("/home/allanca/neurodev_proj/images/iso_switch_biotype_transition.pdf", 
                p_transition, 
                width = 5, 
                height = 8)


# 10. MANE analysis ------------------------------------------------------------
# Import GENCODE GTF
gtf_raw <- read.delim(
  "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz",
  comment.char = "#",
  header = FALSE,
  sep = "\t",
  quote = ""
)

# Keep transcript entries with MANE_Select
mane_lines <- gtf_raw |>
  dplyr::filter(
    V3 == "transcript",
    grepl("MANE_Select", V9)
  )

# Extract attributes
extract_attr <- function(x, field){
  
  stringr::str_match(
    x,
    paste0(field, " \"([^\"]+)\"")
  )[,2]
  
}

# Extract transcript-level MANE annotations
mane_df <- mane_lines |>
  dplyr::transmute(
    gene_name = extract_attr(V9, "gene_name"),
    mane_transcript = extract_attr(V9, "transcript_name"),
    gene_type = extract_attr(V9, "gene_type")
  ) |>
  dplyr::distinct()

# Comment: Define developmental stage order
stages <- c("D0", "D04", "D09", "D37")

# Comment: Reconstruct predominant isoform history for all genes
predominant_isoforms <-
  dominant_iso %>%
  
  # Keep relevant columns
  dplyr::select(
    gene_name,
    stage,
    dominant_iso
  ) %>%
  
  # Convert one row per gene
  tidyr::pivot_wider(
    names_from = stage,
    values_from = dominant_iso
  ) %>%
  
  # Add gene type
  dplyr::left_join(
    txtogene_biotype,
    by = "gene_name"
  ) %>%
  
  # Add MANE annotation
  dplyr::left_join(
    mane_df,
    by = c("gene_name", "gene_type")
  )

# Comment: Convert predominant isoforms into a binary MANE/non-MANE matrix
binary_df <-
  predominant_isoforms %>%
  dplyr::mutate(
    
    D0  = as.integer(D0  == mane_transcript),
    D04 = as.integer(D04 == mane_transcript),
    D09 = as.integer(D09 == mane_transcript),
    D37 = as.integer(D37 == mane_transcript)
    
  ) %>%
  
  # Remove genes without a MANE transcript
  dplyr::filter(
    !is.na(mane_transcript)
  )

# Comment: Identify genes with an isoform switch
switch_genes <-
  unique(
    iso_switch_annotated$gene_name
  )

# Apply to binary_df
binary_df <-
  binary_df %>%
  dplyr::mutate(
    
    switched = dplyr::if_else(
      gene_name %in% switch_genes,
      "Switch",
      "No switch"
    ),
    
    trajectory = paste0(
      D0,
      D04,
      D09,
      D37
    )
    
  ) %>%
  tidyr::drop_na()

# Merge trajectories into biological categories
binary_df <-
  binary_df %>%
  dplyr::mutate(
    
    trajectory_group = dplyr::case_when(
      
      trajectory %in% c(
        "0000"
      ) ~ "Never MANE",
      
      trajectory %in% c(
        "0001",
        "0011",
        "0101",
        "0111"
      ) ~ "MANE in the end",
      
      trajectory %in% c(
        "0010",
        "0100",
        "0110"
      ) ~ "MANE in the middle",
      
      trajectory %in% c(
        "1000",
        "1100",
        "1110",
        "1010"
      ) ~ "Non-MANE in the end",
      
      trajectory %in% c(
        "1001",
        "1011",
        "1101"
      ) ~ "Non-MANE in the middle",
      
      trajectory %in% c(
        "1111"
      ) ~ "Always MANE",
      
      TRUE ~ NA_character_
    )
  ) %>%
  tidyr::drop_na()


# Summarise Sankey
flow_df <-
  binary_df %>%
  dplyr::count(
    switched,
    trajectory_group,
    name = "n"
  ) %>%
  dplyr::mutate(
    total = "Total genes"
  )

# Node colours
node_cols <- c(
  
  "Total genes" = "grey70",
  
  "Switch" = "#48392A",
  "No switch" = "#FBF2C0",
  
  "Never MANE" = "#4C2E05",
  "MANE in the end" = "#7A8450",
  "MANE in the middle" = "#5EB1BF",
  "Non-MANE in the end" = "#EF27A6",
  "Non-MANE in the middle" = "#CBFF4D",
  "Always MANE" = "#CDEDF6"
  
)

# Base Sankey plot
p1 <-
  
  ggplot2::ggplot(
    
    flow_df,
    
    ggplot2::aes(
      
      axis1 = total,
      axis2 = switched,
      axis3 = trajectory_group,
      y = n
      
    )
    
  ) +
  
  ## Flows
  ggalluvial::geom_alluvium(
    
    ggplot2::aes(
      fill = switched
    ),
    
    width = .25,
    alpha = .80
    
  ) +
  
  ## Nodes
  ggalluvial::geom_stratum(
    
    ggplot2::aes(
      fill = after_stat(stratum)
    ),
    
    width = .25,
    colour = "black"
    
  ) +
  
  ## Colours
  ggplot2::scale_fill_manual(
    
    values = node_cols,
    guide = "none"
    
  ) +
  
  ## Axis labels
  ggplot2::scale_x_discrete(
    
    limits = c(
      "Total genes",
      "Switch status",
      "MANE trajectory"
    ),
    
    expand = c(.25, .25)
    
  ) +
  
  ggplot2::labs(
    
    x = NULL,
    y = "Number of genes"
    
  ) +
  
  ggplot2::theme_classic() +
  
  ggplot2::theme(
    
    axis.text.y =
      ggplot2::element_blank(),
    
    axis.ticks.y =
      ggplot2::element_blank(),
    
    axis.line.y =
      ggplot2::element_blank(),
    
    axis.text.x =
      ggplot2::element_text(
        size = 11,
        colour = "black",
        face = "bold",
        angle = 0,
        hjust = 0.5,
        vjust = 0.5
      ),
    
    axis.title =
      ggplot2::element_text(
        face = "bold",
        size = 12
      ),
    
    plot.margin =
      ggplot2::margin(
        t = 10,
        r = 80,
        b = 50,
        l = 80
      )
    
  )

# Extract node positions
gb <- ggplot2::ggplot_build(p1)

nodes <-
  
  gb$data[[2]] %>%
  
  dplyr::mutate(
    
    label = paste0(
      stratum,
      "\n",
      count,
      " (",
      scales::percent(
        prop,
        accuracy = 1
      ),
      ")"
    )
    
  )

# Add labels outside nodes
p1 <-
  
  p1 +
  
  ggplot2::geom_text(
    
    data = nodes,
    
    ggplot2::aes(
      
      x = x,
      
      y = (ymin + ymax) / 2,
      
      label = label
      
    ),
    
    inherit.aes = FALSE,
    
    hjust = dplyr::case_when(
      
      nodes$x == 1 ~ 1.15,
      nodes$x == 3 ~ -0.15,
      TRUE ~ -0.15
      
    ),
    
    size = 2,
    
    fontface = "bold"
    
  )


# Visualize
p1

# Save plot
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/iso_switch_MANE_sankey.pdf",
  plot = p1,
  width = 6.5,
  height = 5
)

# Fraction of genes in each trajectory group that are Switch
trajectory_switch_fraction <-
  binary_df %>%
  dplyr::count(
    trajectory_group,
    switched,
    name = "n"
  ) %>%
  dplyr::group_by(
    trajectory_group
  ) %>%
  dplyr::mutate(
    total = sum(n),
    fraction = n / total,
    percentage = fraction * 100
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(
    trajectory_group,
    dplyr::desc(switched)
  )

# Print
trajectory_switch_fraction

# Saving df
write.csv(
  trajectory_switch_fraction,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/iso_switch_MANE_df.csv",
  row.names = FALSE
)


# 11. Full iso switch and coexpression -----------------------------------------
# Filtering iso_switch_annotated
full_switch_filt <- iso_switch_annotated %>%
  dplyr::filter(
    n_transitions == 3,
    gene_type == "lncRNA"
  )

# Dominant isoform at D0 (comes from prev_iso of the D04 transition)
d0_df <- full_switch_filt %>%
  filter(stage == "D04") %>%
  transmute(
    gene_name,
    gene_type,
    D0_iso = prev_iso
  )

# Dominant isoforms at D04, D09 and D37
later_df <- full_switch_filt %>%
  dplyr::select(
    gene_name,
    gene_type,
    stage,
    transcript_name
  ) %>%
  pivot_wider(
    names_from = stage,
    values_from = transcript_name,
    names_glue = "{stage}_iso"
  )

# Combine into final dataframe
dominant_isoforms <- d0_df %>%
  left_join(
    later_df,
    by = c("gene_name", "gene_type")
  ) %>%
  relocate(gene_name, gene_type, D0_iso, D04_iso, D09_iso, D37_iso)

# Visualize
dominant_isoforms

# Reading dataframe
module_score <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_scores.csv"
)

# Create a long dataframe of dominant isoforms
dominant_long <- dominant_isoforms %>%
  pivot_longer(
    cols = c(D0_iso, D04_iso, D09_iso, D37_iso),
    names_to = "stage",
    values_to = "transcript_name"
  ) %>%
  mutate(
    stage = gsub("_iso", "", stage),
    stage = factor(stage, levels = c("D0", "D04", "D09", "D37"))
  )

# Join module information
dominant_modules <- dominant_long %>%
  left_join(
    module_score %>%
      dplyr::select(transcript_name, moduleColors),
    by = "transcript_name"
  )

# Keep only genes whose dominant isoforms belong to four different modules (NO GENE)
genes_four_modules <- dominant_modules %>%
  group_by(gene_name) %>%
  filter(
    n_distinct(moduleColors, na.rm = TRUE) == 4
  ) %>%
  ungroup()

# Only "ENSG00000248605" had their 4 dominant isoform included into a coexpression module

