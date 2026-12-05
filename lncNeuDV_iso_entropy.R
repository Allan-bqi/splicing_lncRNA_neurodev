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


# 1. Upload data ---------------------------------------------------------------
# TPM table
TPM_full <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv"
)

# Set transcript names as rownames
TPM_full <- TPM_full %>%
  column_to_rownames("...1")

# Reference transcriptome
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta"
)

# Transcript to gene mapping
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(
    transcript_name,
    gene_name
  )


# 2. Adjusting data ------------------------------------------------------------
# Convert TPM matrix to long format
TPM_long <- TPM_full %>%
  
  # Convert to dataframe
  base::as.data.frame() %>%
  
  # Move transcript names to column
  tibble::rownames_to_column(
    var = "transcript_name"
  ) %>%
  
  # Convert to long format
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "sample",
    values_to = "TPM"
  )

# Extract developmental stage
TPM_long <- TPM_long %>%
  
  # Extract stage from sample name
  dplyr::mutate(
    stage = stringr::str_extract(
      sample,
      "^[^_]+"
    )
  )

# Add gene names
TPM_long <- TPM_long %>%
  
  # Add gene annotation
  dplyr::left_join(
    txtogene_small,
    by = "transcript_name"
  )

# Remove transcripts without gene annotation
TPM_long <- TPM_long %>%
  
  # Keep annotated transcripts only
  dplyr::filter(
    !is.na(gene_name)
  )


# 3. Stage summarization -------------------------------------------------------
# Compute mean TPM per stage
TPM_stage <- TPM_long %>%
  
  # Group by transcript and stage
  dplyr::group_by(
    gene_name,
    transcript_name,
    stage
  ) %>%
  
  # Compute mean TPM across replicates
  dplyr::summarise(
    mean_TPM = mean(
      TPM,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Remove genes with single isoform
TPM_stage <- TPM_stage %>%
  dplyr::group_by(
    gene_name,
    stage
  ) %>%
  dplyr::filter(
    dplyr::n_distinct(transcript_name) > 1
  ) %>%
  dplyr::ungroup()

# Recompute isoform fractions
TPM_stage <- TPM_stage %>%
  dplyr::group_by(
    gene_name,
    stage
  ) %>%
  dplyr::mutate(
    
    total_TPM = sum(
      mean_TPM,
      na.rm = TRUE
    ),
    
    isoform_fraction = dplyr::if_else(
      total_TPM > 0,
      mean_TPM / total_TPM,
      NA_real_
    )
  ) %>%
  dplyr::ungroup()

# Remove undefined cases
TPM_stage <- TPM_stage %>%
  dplyr::filter(
    !is.na(isoform_fraction)
  )


# 4. Assigning biotype ---------------------------------------------------------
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

# Removing cols
tx_biotype <- txtogene_vh48 %>%
  dplyr::select(5, 6, 8) %>%
  distinct()

# Merging
biotype_map <-  dplyr::left_join(
    tx_biotype,
    txtogene_biotype,
    by = "gene_name"
  ) %>%
  dplyr::select(transcript_name, transcript_type, gene_type)

# Assigning biotype
TPM_stage_mapped <- dplyr::left_join(
  TPM_stage,
  biotype_map,
  by = "transcript_name", "gene_name"
)


# 5. Calculate entropy metrics -------------------------------------------------
# Compute entropy metrics
entropy_df <- TPM_stage_mapped %>%
  
  # Remove invalid isoform fractions
  dplyr::filter(
    !is.na(isoform_fraction),
    isoform_fraction > 0
  ) %>%
  
  # Keep only lncRNA and protein-coding genes
  dplyr::filter(
    gene_type %in% c(
      "lncRNA",
      "protein_coding"
    )
  ) %>%
  
  # Group data by gene, gene type, and stage
  dplyr::group_by(
    gene_name,
    gene_type,
    stage
  ) %>%
  
  # Compute entropy statistics
  dplyr::summarise(
    
    # Compute Shannon entropy
    raw_entropy = -sum(
      isoform_fraction *
        log2(isoform_fraction)
    ),
    
    # Count detected isoforms
    n_isoforms = dplyr::n_distinct(
      transcript_name
    ),
    
    .groups = "drop"
  )

# Normalize entropy values
entropy_df <- entropy_df %>%
  
  # Compute normalized entropy
  dplyr::mutate(
    
    # Normalize entropy according to isoform number
    normalized_entropy = dplyr::case_when(
      
      # Set entropy to zero for genes with one isoform
      n_isoforms <= 1 ~ 0,
      
      # Apply normalization formula
      TRUE ~ raw_entropy / log2(n_isoforms)
    )
  )

# Define developmental stage order
entropy_df$stage <- factor(
  entropy_df$stage,
  levels = c(
    "D0",
    "D04",
    "D09",
    "D37"
  )
)


# 6. Calculate summary statiscs ------------------------------------------------
# Compute summary statistics for raw entropy
raw_entropy_summary <- entropy_df %>%
  
  # Group by stage and gene type
  dplyr::group_by(
    stage,
    gene_type
  ) %>%
  
  # Calculate mean and standard error
  dplyr::summarise(
    
    # Compute mean raw entropy
    mean_entropy = mean(
      raw_entropy,
      na.rm = TRUE
    ),
    
    # Compute standard error
    se_entropy = stats::sd(
      raw_entropy,
      na.rm = TRUE
    ) / sqrt(dplyr::n()),
    
    .groups = "drop"
  )

# Compute summary statistics for normalized entropy
normalized_entropy_summary <- entropy_df %>%
  
  # Group by stage and gene type
  dplyr::group_by(
    stage,
    gene_type
  ) %>%
  
  # Calculate mean and standard error
  dplyr::summarise(
    
    # Compute mean normalized entropy
    mean_entropy = mean(
      normalized_entropy,
      na.rm = TRUE
    ),
    
    # Compute standard error
    se_entropy = stats::sd(
      normalized_entropy,
      na.rm = TRUE
    ) / sqrt(dplyr::n()),
    
    .groups = "drop"
  )

# Compute summary statistics for isoform counts
isoform_count_summary <- entropy_df %>%
  
  # Group by stage and gene type
  dplyr::group_by(
    stage,
    gene_type
  ) %>%
  
  # Calculate mean and standard error
  dplyr::summarise(
    
    # Compute mean number of isoforms
    mean_n_isoforms = mean(
      n_isoforms,
      na.rm = TRUE
    ),
    
    # Compute standard error
    se_n_isoforms = stats::sd(
      n_isoforms,
      na.rm = TRUE
    ) / sqrt(dplyr::n()),
    
    .groups = "drop"
  )

# Summarize entropy as a function of isoform number
entropy_relation_summary <- entropy_df %>%
  
  # Group by stage, gene type, and isoform count
  dplyr::group_by(
    stage,
    gene_type,
    n_isoforms
  ) %>%
  
  # Compute entropy statistics
  dplyr::summarise(
    
    # Compute mean normalized entropy
    mean_entropy = mean(
      normalized_entropy,
      na.rm = TRUE
    ),
    
    # Compute entropy standard deviation
    sd_entropy = stats::sd(
      normalized_entropy,
      na.rm = TRUE
    ),
    
    # Count observations
    n = dplyr::n(),
    
    # Compute standard error
    se_entropy = dplyr::if_else(
      n > 1,
      sd_entropy / sqrt(n),
      0
    ),
    
    .groups = "drop"
  )


# 7. Statistical testing -------------------------------------------------------
# Perform statistical tests for raw entropy
raw_entropy_stats <- entropy_df %>%
  
  # Group by stage
  dplyr::group_by(stage) %>%
  
  # Compute Wilcoxon test
  dplyr::summarise(
    
    # Extract p-value
    p_value = stats::wilcox.test(
      raw_entropy ~ gene_type
    )$p.value,
    
    # Define significance label
    label = dplyr::if_else(
      p_value < 0.05,
      "*",
      "ns"
    ),
    
    # Define y-axis position
    y_pos = max(
      mean(raw_entropy),
      na.rm = TRUE
    ) * 1.08,
    
    .groups = "drop"
  )

# Perform statistical tests for normalized entropy
normalized_entropy_stats <- entropy_df %>%
  
  # Group by stage
  dplyr::group_by(stage) %>%
  
  # Compute Wilcoxon test
  dplyr::summarise(
    
    # Extract p-value
    p_value = stats::wilcox.test(
      normalized_entropy ~ gene_type
    )$p.value,
    
    # Define significance label
    label = dplyr::if_else(
      p_value < 0.05,
      "*",
      "ns"
    ),
    
    # Define y-axis position
    y_pos = max(
      mean(normalized_entropy),
      na.rm = TRUE
    ) * 1.34,
    
    .groups = "drop"
  )

# Perform statistical tests for isoform counts
isoform_stats <- entropy_df %>%
  
  # Group by stage
  dplyr::group_by(stage) %>%
  
  # Compute Wilcoxon test
  dplyr::summarise(
    
    # Extract p-value
    p_value = stats::wilcox.test(
      n_isoforms ~ gene_type
    )$p.value,
    
    # Define significance label
    label = dplyr::if_else(
      p_value < 0.05,
      "*",
      "ns"
    ),
    
    # Define y-axis position
    y_pos = max(
      mean(n_isoforms),
      na.rm = TRUE
    ) * 1.1,
    
    .groups = "drop"
  )


# 8. Plotting ------------------------------------------------------------------
# Generate raw entropy plot
p_raw_entropy <- ggplot2::ggplot(
  raw_entropy_summary,
  ggplot2::aes(
    x = stage,
    y = mean_entropy,
    color = gene_type,
    group = gene_type
  )
) +
  
  # Add line plot
  ggplot2::geom_line(
    linewidth = 1.2
  ) +
  
  # Add points
  ggplot2::geom_point(
    size = 3
  ) +
  
  # Add error bars
  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = mean_entropy - se_entropy,
      ymax = mean_entropy + se_entropy
    ),
    width = 0.15
  ) +
  
  # Add significance labels
  ggplot2::geom_text(
    data = raw_entropy_stats,
    ggplot2::aes(
      x = stage,
      y = y_pos,
      label = label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 5
  ) +
  
  # Define colors
  ggplot2::scale_color_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define labels
  ggplot2::labs(
    x = "Stage",
    y = expression(
      italic(H) ~ "(mean" %+-% "SE)"
    )
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Remove legend
  ggplot2::theme(
    legend.position = "none"
  )

# Generate normalized entropy plot
p_norm_entropy <- ggplot2::ggplot(
  normalized_entropy_summary,
  ggplot2::aes(
    x = stage,
    y = mean_entropy,
    color = gene_type,
    group = gene_type
  )
) +
  
  # Add line plot
  ggplot2::geom_line(
    linewidth = 1.2
  ) +
  
  # Add points
  ggplot2::geom_point(
    size = 3
  ) +
  
  # Add error bars
  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = mean_entropy - se_entropy,
      ymax = mean_entropy + se_entropy
    ),
    width = 0.15
  ) +
  
  # Add significance labels
  ggplot2::geom_text(
    data = normalized_entropy_stats,
    ggplot2::aes(
      x = stage,
      y = y_pos,
      label = label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 5
  ) +
  
  # Define colors
  ggplot2::scale_color_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define y-axis limits
  ggplot2::ylim(0, 1.05) +
  
  # Define labels
  ggplot2::labs(
    x = "Stage",
    y = expression(
      italic(H)^"*" ~ "(mean" %+-% "SE)"
    )
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Remove legend
  ggplot2::theme(
    legend.position = "none"
  )

# Generate isoform count plot
p_n_isoforms <- ggplot2::ggplot(
  isoform_count_summary,
  ggplot2::aes(
    x = stage,
    y = mean_n_isoforms,
    color = gene_type,
    group = gene_type
  )
) +
  
  # Add line plot
  ggplot2::geom_line(
    linewidth = 1.2
  ) +
  
  # Add points
  ggplot2::geom_point(
    size = 3
  ) +
  
  # Add error bars
  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = mean_n_isoforms - se_n_isoforms,
      ymax = mean_n_isoforms + se_n_isoforms
    ),
    width = 0.15
  ) +
  
  # Add significance labels
  ggplot2::geom_text(
    data = isoform_stats,
    ggplot2::aes(
      x = stage,
      y = y_pos,
      label = label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 5
  ) +
  
  # Define colors
  ggplot2::scale_color_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define labels
  ggplot2::labs(
    x = "Stage",
    y = expression(
      paste("# isoforms ", "(", mean %+-% SE, ")")
    )
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Remove legend
  ggplot2::theme(
    legend.position = "none"
  )

# Generate entropy versus isoform count plot
p_entropy_relation <- ggplot2::ggplot(
  entropy_relation_summary,
  ggplot2::aes(
    x = n_isoforms,
    y = mean_entropy,
    color = gene_type,
    fill = gene_type,
    group = interaction(
      gene_type,
      stage
    )
  )
) +
  
  # Add confidence interval ribbons
  ggplot2::geom_ribbon(
    ggplot2::aes(
      ymin = mean_entropy - se_entropy,
      ymax = mean_entropy + se_entropy
    ),
    alpha = 0.2,
    color = NA
  ) +
  
  # Add line trajectories
  ggplot2::geom_line(
    linewidth = 1
  ) +
  
  # Separate plots by stage
  ggplot2::facet_wrap(
    ~ stage,
    nrow = 1
  ) +
  
  # Define line colors
  ggplot2::scale_color_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define fill colors
  ggplot2::scale_fill_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define labels
  ggplot2::labs(
    x = "# isoforms",
    y = expression(
      italic(H)^"*" ~ "(mean" %+-% "SE)"
    )
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Customize theme
  ggplot2::theme(
    
    # Format facet labels
    strip.text = ggplot2::element_text(
      face = "bold"
    ),
    
    # Place legend on the right
    legend.position = "right",
    
    # Remove legend title
    legend.title = ggplot2::element_blank()
  )

# Combine plots into panel
entropy_panel <- cowplot::plot_grid(
  
  # Add isoform count plot
  p_n_isoforms,
  
  # Add raw entropy plot
  p_raw_entropy,
  
  # Add normalized entropy plot
  p_norm_entropy,
  
  # Add entropy relation plot
  p_entropy_relation,
  
  # Define relative widths
  rel_widths = c(
    1,
    1,
    1,
    4
  ),
  
  # Arrange plots in one row
  nrow = 1,
  
  # Align horizontally
  align = "h"
)

# Display panel
print(entropy_panel)

# Save panel
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/iso_switch_entropy_panel.pdf",
  plot = entropy_panel,
  width = 14.5,
  height = 2
)


# # 9. (NO) Normalized entropy per abundance ranges ------------------------------
# # Entry is entropy_df (section 5)
# # Calculate total gene expression per stage
# gene_TPM_df <- TPM_stage_mapped %>%
#   
#   # Keep only analyzed gene classes
#   dplyr::filter(
#     gene_type %in% c(
#       "lncRNA",
#       "protein_coding"
#     )
#   ) %>%
#   
#   # Sum isoform expression per gene
#   dplyr::group_by(
#     gene_name,
#     gene_type,
#     stage
#   ) %>%
#   
#   dplyr::summarise(
#     
#     # Total gene TPM
#     total_gene_TPM = sum(
#       mean_TPM,
#       na.rm = TRUE
#     ),
#     
#     .groups = "drop"
#   )
# 
# # Define TPM expression ranges
# gene_TPM_df <- gene_TPM_df %>%
#   
#   dplyr::mutate(
#     
#     TPM_range = dplyr::case_when(
#       
#       total_gene_TPM < 1 ~ "<1",
#       
#       total_gene_TPM >= 1 &
#         total_gene_TPM < 10 ~ "1-10",
#       
#       total_gene_TPM >= 10 &
#         total_gene_TPM < 100 ~ "10-100",
#       
#       total_gene_TPM >= 100 ~ ">100"
#       
#     )
#   )
# 
# 
# # Define ordering
# gene_TPM_df$TPM_range <- factor(
#   gene_TPM_df$TPM_range,
#   levels = c(
#     "<1",
#     "1-10",
#     "10-100",
#     ">100"
#   )
# )
# 
# # Add TPM ranges to entropy dataframe
# entropy_TPM_df <- entropy_df %>%
#   
#   dplyr::left_join(
#     gene_TPM_df,
#     by = c(
#       "gene_name",
#       "gene_type",
#       "stage"
#     )
#   ) %>%
#   
#   # Remove genes without expression classification
#   dplyr::filter(
#     !is.na(TPM_range)
#   )
# 
# # Summary statistics
# entropy_TPM_summary <- entropy_TPM_df %>%
#   
#   dplyr::group_by(
#     stage,
#     TPM_range,
#     gene_type
#   ) %>%
#   
#   dplyr::summarise(
#     
#     mean_entropy = mean(
#       normalized_entropy,
#       na.rm = TRUE
#     ),
#     
#     se_entropy = stats::sd(
#       normalized_entropy,
#       na.rm = TRUE
#     ) / sqrt(
#       dplyr::n()
#     ),
#     
#     n = dplyr::n(),
#     
#     .groups = "drop"
#   )
# 
# # Statistical comparison
# entropy_TPM_stats <- entropy_TPM_df %>%
#   
#   dplyr::group_by(
#     stage,
#     TPM_range
#   ) %>%
#   
#   dplyr::summarise(
#     
#     p_value = stats::wilcox.test(
#       normalized_entropy ~ gene_type
#     )$p.value,
#     
#     label = dplyr::if_else(
#       p_value < 0.05,
#       "*",
#       "ns"
#     ),
#     
#     y_pos = max(
#       normalized_entropy,
#       na.rm = TRUE
#     ) * 1.1,
#     
#     .groups = "drop"
#   )
# 
# # Plot
# p_entropy_TPM <- ggplot2::ggplot(
#   entropy_TPM_summary,
#   ggplot2::aes(
#     x = stage,
#     y = mean_entropy,
#     colour = gene_type,
#     group = gene_type
#   )
# ) +
#   
#   ggplot2::geom_line(
#     linewidth = 1.2
#   ) +
#   
#   ggplot2::geom_point(
#     size = 3
#   ) +
#   
#   ggplot2::geom_errorbar(
#     ggplot2::aes(
#       ymin = mean_entropy - se_entropy,
#       ymax = mean_entropy + se_entropy
#     ),
#     width = 0.15
#   ) +
#   
#   ggplot2::facet_wrap(
#     ~ TPM_range,
#     nrow = 1
#   ) +
#   
#   ggplot2::geom_text(
#     data = entropy_TPM_stats,
#     ggplot2::aes(
#       x = stage,
#       y = y_pos,
#       label = label
#     ),
#     inherit.aes = FALSE,
#     color = "black",
#     size = 5
#   ) +
#   
#   ggplot2::scale_colour_manual(
#     values = c(
#       "lncRNA" = "#41521F",
#       "protein_coding" = "#04F06A"
#     )
#   ) +
#   
#   ggplot2::scale_y_continuous(
#     limits = c(
#       0,
#       1.05
#     )
#   ) +
#   
#   ggplot2::labs(
#     x = "Stage",
#     y = expression(
#       italic(H)^"*" ~ "(mean" %+-% "SE)"
#     ),
#     colour = NULL
#   ) +
#   
#   ggplot2::theme_classic() +
#   
#   ggplot2::theme(
#     
#     strip.text = ggplot2::element_text(
#       face = "bold"
#     ),
#     
#     legend.position = "right"
#   )
# 
# # Visualize
# print(p_entropy_TPM)
# 
# 
