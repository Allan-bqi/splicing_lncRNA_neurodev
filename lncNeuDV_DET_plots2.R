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
library(ggh4x)
library(ggtranscript)
library(patchwork)
library(rtracklayer)   # only needed to read exon coordinates from the GTF


# 1. Upload data ---------------------------------------------------------------
# Uploading
full_df <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Assigning regulation
filtered_df <- full_df %>%
  mutate(direction = if_else( log2FC > 0, "Up", "Down")) 

# (Optional) Removing subsequent phases comparison
filtered_df <- filtered_df %>%
  dplyr::filter(!comparison %in% c("D09_D37", "D04_D09")) %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(abs(log2FC) > 1)

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Summerizing reference table
tx2type_small <- txtogene_vh48 %>%
  dplyr::select(transcript_name, transcript_type) %>%
  dplyr::distinct()

# Summerizing reference table
tx2gene_small <- txtogene_vh48 %>%
  dplyr::select(transcript_name, gene_name) %>%
  dplyr::distinct()

# TPM table
TPM_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Adjusting
TPM_full <- column_to_rownames(TPM_full, "...1")

# Reading metadata
meta_df <- readr::read_csv("/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv") |>
  dplyr::select(Run, cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()

# Read monotonically altered transcripts
core_df <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/overlap_tables/transcripts_shared_all_3_phases.csv")

# Read event mapping df
event2tx <- read_csv("/home/allanca/neurodev_proj/suppa2/event_mapping.csv")

# Define the SUPPA2 directory
psi_dir <- "/home/allanca/neurodev_proj/suppa2/psi"

# Identify all raw SUPPA2 PSI files
psi_files <- list.files(
  psi_dir,
  pattern = "\\.psi$",
  full.names = TRUE
)

# Read the raw PSI files
psi_list <- lapply(
  psi_files,
  read.delim,
  check.names = FALSE
)

# Assign event-type names to the PSI objects
names(psi_list) <- sub(
  "\\.psi$",
  "",
  basename(psi_files)
)

# Load the complete SUPPA2 differential splicing results
DSE_all <- readr::read_csv(
  "/home/allanca/neurodev_proj/suppa2/DSE_all.csv"
)


# 2. Monotonically altered protein-coding transcripts htmap --------------------
# Define comparison order
comparison_order <- c(
  "D0_D04",
  "D0_D09",
  "D0_D37"
)

# Define genes expected to increase during neuronal differentiation
genes_increasing <- c(
  # Neuronal cytoskeleton and structural maturation
  "TUBB3",
  "MAP2",
  "MAP1A",
  "MAP6",
  "NEFL",
  "NEFM",
  "NEFH",
  "STMN2",
  "GAP43",
  "DCLK2",
  
  # Synaptic organization and neuronal communication
  "RBFOX3",
  "SNAP25",
  "SYT1",
  "SYP",
  "SYN1",
  "DLG4",
  "APBA1",
  "ADGRL3",
  "CLSTN2",
  "CPE",
  "PDE10A",
  
  # Neuronal adhesion, guidance and signaling
  "NCAM1",
  "CDH10",
  "CDH6",
  "EPHA7",
  "CNTFR",
  "CXCR4",
  "GPM6B",
  "SHC3",
  "ST8SIA4",
  "RTN4RL1",
  
  # Neuronal lineage specification and development
  "NEUROD1",
  "TBR1",
  "POU3F2",
  "RFX4",
  "DACH1",
  "LMX1B",
  "MEIS1",
  "NR2F2",
  "ZFHX3",
  
  # Neurotransmitter receptors and neuronal excitability
  "SLC17A6",
  "SLC17A7",
  "GRIA2",
  "GRIN1",
  "CAMK2A",
  "KCNJ6"
)

# Define genes expected to decrease during neuronal differentiation
genes_decreasing <- c(
  # Core pluripotency maintenance
  "POU5F1",
  "NANOG",
  "LIN28A",
  "L1TD1",
  "ZFP42",
  "UTF1",
  "PRDM14",
  "SALL4",
  
  # Pluripotency-associated and early embryonic markers
  "DNMT3B",
  "GDF3",
  "LEFTY1",
  "LEFTY2",
  "DPPA4",
  "TDGF1",
  "TERT",
  "POLR3G"
)

# Remove duplicated gene symbols
genes_increasing <- unique(
  genes_increasing
)

# Remove duplicated gene symbols
genes_decreasing <- unique(
  genes_decreasing
)

# Select protein-coding transcripts from core_df
protein_coding_tx <- core_df |>
  dplyr::filter(
    transcript_type == "protein_coding",
    !is.na(transcript_name)
  ) |>
  dplyr::distinct(transcript_name)

# Retrieve gene names associated with selected transcripts
protein_coding_tx <- protein_coding_tx |>
  dplyr::left_join(
    tx2gene_small |>
      dplyr::select(
        transcript_name,
        gene_name
      ) |>
      dplyr::distinct(transcript_name, .keep_all = TRUE),
    by = "transcript_name"
  ) |>
  dplyr::mutate(
    gene_name = dplyr::coalesce(
      gene_name,
      transcript_name
    )
  )

# Collect log2FC values for the selected comparisons
heatmap_long <- filtered_df |>
  dplyr::filter(
    transcript_name %in% protein_coding_tx$transcript_name,
    comparison %in% comparison_order
  ) |>
  dplyr::select(
    transcript_name,
    comparison,
    log2FC
  ) |>
  dplyr::mutate(
    log2FC = as.numeric(log2FC)
  ) |>
  dplyr::group_by(
    transcript_name,
    comparison
  ) |>
  dplyr::summarise(
    log2FC = if (all(is.na(log2FC))) {
      NA_real_
    } else {
      mean(log2FC, na.rm = TRUE)
    },
    .groups = "drop"
  )

# Reshape log2FC values into a wide matrix
heatmap_df <- heatmap_long |>
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = log2FC
  )

# Add transcripts without differential expression results
heatmap_df <- protein_coding_tx |>
  dplyr::left_join(
    heatmap_df,
    by = "transcript_name"
  )

# Ensure all comparisons are represented and fill missing values with zero
heatmap_df <- heatmap_df |>
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(comparison_order),
      ~ tidyr::replace_na(.x, 0)
    )
  )


# Preserve the original transcript order before clustering
heatmap_df <- heatmap_df |>
  dplyr::arrange(
    transcript_name
  )

# Convert differential expression values into a matrix
mat <- heatmap_df |>
  dplyr::select(
    dplyr::all_of(comparison_order)
  ) |>
  as.matrix()

# Assign transcript names to matrix rows
rownames(mat) <- heatmap_df$transcript_name

# Identify the transcript with the greatest absolute D0_D37 log2FC
# for each literature-informed candidate gene
highlight_df <- heatmap_df |>
  dplyr::filter(
    gene_name %in% c(
      genes_increasing,
      genes_decreasing
    )
  ) |>
  dplyr::mutate(
    abs_log2FC = abs(D0_D37)
  ) |>
  dplyr::group_by(gene_name) |>
  dplyr::slice_max(
    order_by = abs_log2FC,
    n = 1,
    with_ties = FALSE
  ) |>
  dplyr::ungroup()

# Identify candidate genes absent from the heatmap dataset
missing_candidate_genes <- setdiff(
  c(genes_increasing, genes_decreasing),
  unique(heatmap_df$gene_name)
)

# Report candidate genes not found in the dataset
if (length(missing_candidate_genes) > 0) {
  message(
    "Candidate genes not found: ",
    paste(missing_candidate_genes, collapse = ", ")
  )
}

# Identify highlighted transcript row positions
label_idx <- which(
  rownames(mat) %in% highlight_df$transcript_name
)

# Retrieve transcript labels in heatmap row order
label_names <- rownames(mat)[label_idx]

# Initialize transcript label annotation
label_ha <- NULL

# Generate transcript labels only when candidate transcripts are available
if (length(label_idx) > 0) {
  
  # Generate selected transcript labels with connecting lines
  label_ha <- ComplexHeatmap::rowAnnotation(
    labels = ComplexHeatmap::anno_mark(
      at = label_idx,
      labels = label_names,
      which = "row",
      side = "right",
      
      # Define transcript label typography
      labels_gp = grid::gpar(
        fontsize = 6,
        fontface = "bold",
        col = "black"
      ),
      
      # Define annotation connector width
      link_width = grid::unit(
        3,
        "mm"
      ),
      
      # Define spacing around transcript labels
      padding = grid::unit(
        0.5,
        "mm"
      )
    ),
    
    # Hide annotation title
    show_annotation_name = FALSE
  )
}

# Create color scale with zero as the central reference
mat_min <- min(mat, na.rm = TRUE)

# Retrieve maximum matrix value
mat_max <- max(mat, na.rm = TRUE)

# Avoid duplicated breakpoints
if (mat_min >= 0) {
  mat_min <- -1e-6
}

# Avoid duplicated breakpoints
if (mat_max <= 0) {
  mat_max <- 1e-6
}

# Create color scale
col_fun <- circlize::colorRamp2(
  c(
    mat_min,
    0,
    mat_max
  ),
  c(
    "#4575b4",
    "white",
    "#d73027"
  )
)

# Construct the differential expression heatmap
ht <- ComplexHeatmap::Heatmap(
  mat,
  
  # Define heatmap name and color scale
  name = "log2FC",
  col = col_fun,
  
  # Add selected transcript labels
  right_annotation = label_ha,
  
  # Define heatmap cell borders
  rect_gp = grid::gpar(
    col = "white",
    lwd = 0.3
  ),
  
  # Perform hierarchical clustering of transcripts
  cluster_rows = TRUE,
  
  # Preserve predefined comparison order
  cluster_columns = FALSE,
  
  # Display row dendrogram
  show_row_dend = TRUE,
  
  # Hide column dendrogram
  show_column_dend = FALSE,
  
  # Hide individual row names
  show_row_names = FALSE,
  
  # Display comparison names
  show_column_names = TRUE,
  
  # Define comparison label typography
  column_names_gp = grid::gpar(
    fontsize = 9,
    fontface = "bold"
  ),
  
  # Define comparison label position
  column_names_side = "bottom",
  
  # Define row clustering distance
  clustering_distance_rows = "euclidean",
  
  # Define row clustering method
  clustering_method_rows = "ward.D2",
  
  # Define heatmap legend
  heatmap_legend_param = list(
    title = "log2FC",
    title_gp = grid::gpar(
      fontsize = 9,
      fontface = "bold"
    ),
    labels_gp = grid::gpar(
      fontsize = 8
    ),
    at = c(
      mat_min,
      0,
      mat_max
    ),
    labels = round(
      c(mat_min, 0, mat_max),
      2
    ),
    border = "grey60"
  ),
  
  # Remove unnecessary titles
  column_title = NULL,
  row_title = NULL,
  
  # Rasterize heatmap cells
  use_raster = TRUE,
  raster_quality = 2
)

# Open PDF graphics device
grDevices::cairo_pdf(
  "/home/allanca/neurodev_proj/images/htmap_total_overlap_pc.pdf",
  width = 2.5,
  height = 6
)

# Draw heatmap and display legends
ComplexHeatmap::draw(
  ht,
  merge_legends = TRUE,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# Close PDF graphics device
grDevices::dev.off()


# 3. Monotonically altered lncRNA transcripts heatmap --------------------------
# Define comparison order
comparison_order <- c(
  "D0_D04",
  "D0_D09",
  "D0_D37"
)

# Renaming
tx2gene_df <- tx2gene_small

# Collect gene names associated with lncRNAs in core_df
lncrna_genes <- core_df |>
  dplyr::filter(
    transcript_type == "lncRNA",
    !is.na(transcript_name)
  ) |>
  dplyr::distinct(
    transcript_name
  ) |>
  dplyr::left_join(
    tx2gene_df |>
      dplyr::select(
        transcript_name,
        gene_name
      ) |>
      dplyr::distinct(
        transcript_name,
        .keep_all = TRUE
      ),
    by = "transcript_name"
  ) |>
  dplyr::filter(
    !is.na(gene_name),
    gene_name != ""
  ) |>
  dplyr::distinct(
    gene_name
  )

# Collect all transcripts belonging to the selected lncRNA genes
lncrna_tx <- filtered_df |>
  dplyr::filter(
    comparison %in% comparison_order
  ) |>
  dplyr::distinct(
    transcript_name
  ) |>
  dplyr::left_join(
    tx2gene_df |>
      dplyr::select(
        transcript_name,
        gene_name
      ) |>
      dplyr::distinct(
        transcript_name,
        .keep_all = TRUE
      ),
    by = "transcript_name"
  ) |>
  dplyr::filter(
    gene_name %in% lncrna_genes$gene_name
  ) |>
  dplyr::distinct(
    transcript_name,
    .keep_all = TRUE
  )

# Collect log2FC values for all selected transcripts
heatmap_long <- filtered_df |>
  dplyr::filter(
    transcript_name %in% lncrna_tx$transcript_name,
    comparison %in% comparison_order
  ) |>
  dplyr::select(
    transcript_name,
    comparison,
    log2FC
  ) |>
  dplyr::mutate(
    log2FC = as.numeric(log2FC)
  ) |>
  dplyr::group_by(
    transcript_name,
    comparison
  ) |>
  dplyr::summarise(
    log2FC = if (all(is.na(log2FC))) {
      NA_real_
    } else {
      mean(log2FC, na.rm = TRUE)
    },
    .groups = "drop"
  )

# Reshape log2FC values into a wide matrix
heatmap_df <- heatmap_long |>
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = log2FC
  )

# Add gene names to the differential expression results
heatmap_df <- heatmap_df |>
  dplyr::left_join(
    lncrna_tx,
    by = "transcript_name"
  )

# Ensure all comparisons are represented
for (comparison in comparison_order) {
  
  # Add missing comparison columns when necessary
  if (!comparison %in% colnames(heatmap_df)) {
    heatmap_df[[comparison]] <- 0
  }
}

# Replace missing log2FC values with zero
heatmap_df <- heatmap_df |>
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(comparison_order),
      ~ tidyr::replace_na(.x, 0)
    )
  )

# Preserve gene and transcript ordering before clustering
heatmap_df <- heatmap_df |>
  dplyr::arrange(
    gene_name,
    transcript_name
  )

# Define gene order for row splitting
gene_order <- unique(
  heatmap_df$gene_name
)

# Convert differential expression values into a matrix
mat <- heatmap_df |>
  dplyr::select(
    dplyr::all_of(comparison_order)
  ) |>
  as.matrix()

# Assign transcript names to matrix rows
rownames(mat) <- heatmap_df$transcript_name

# Define gene groups using the same order as the matrix
gene_split <- factor(
  heatmap_df$gene_name,
  levels = gene_order
)

# Define a manually selected color palette for lncRNA genes
gene_palette <- grDevices::hcl.colors(
  n = length(gene_order),
  palette = "Dark 3"
)

# Assign gene names to the manually generated colors
names(gene_palette) <- gene_order

# Create the gene metadata annotation with black labels
gene_ha <- ComplexHeatmap::rowAnnotation(
  gene_name = ComplexHeatmap::anno_block(
    gp = grid::gpar(
      fill = NA,
      col = NA
    ),
    labels = gene_order,
    labels_gp = grid::gpar(
      fontsize = 6,
      fontface = "bold",
      col = "black"
    ),
    labels_rot = 0,
    width = grid::unit(
      22,
      "mm"
    )
  ),
  
  # Hide annotation title
  show_annotation_name = FALSE
)

# Retrieve minimum matrix value
mat_min <- min(mat, na.rm = TRUE)

# Retrieve maximum matrix value
mat_max <- max(mat, na.rm = TRUE)

# Avoid duplicated breakpoints
if (mat_min >= 0) {
  mat_min <- -1e-6
}

# Avoid duplicated breakpoints
if (mat_max <= 0) {
  mat_max <- 1e-6
}

# Create color scale with zero as the central reference
col_fun <- circlize::colorRamp2(
  c(
    mat_min,
    0,
    mat_max
  ),
  c(
    "#4575b4",
    "white",
    "#d73027"
  )
)

# Construct the differential expression heatmap
ht <- ComplexHeatmap::Heatmap(
  mat,
  
  # Define heatmap name and color scale
  name = "log2FC",
  col = col_fun,
  
  # Add gene metadata annotation
  right_annotation = gene_ha,
  
  # Split rows by lncRNA gene
  row_split = gene_split,
  
  # Cluster transcripts independently within each gene
  cluster_rows = TRUE,
  cluster_row_slices = FALSE,
  
  # Preserve predefined comparison order
  cluster_columns = FALSE,
  
  # Display row dendrograms
  show_row_dend = TRUE,
  
  # Hide column dendrogram
  show_column_dend = FALSE,
  
  # Hide individual transcript names
  show_row_names = FALSE,
  
  # Display comparison names
  show_column_names = TRUE,
  
  # Define comparison label typography
  column_names_gp = grid::gpar(
    fontsize = 9,
    fontface = "bold"
  ),
  
  # Define comparison label position
  column_names_side = "bottom",
  
  # Define row clustering distance
  clustering_distance_rows = "euclidean",
  
  # Define row clustering method
  clustering_method_rows = "ward.D2",
  
  # Define split title visibility
  row_title = NULL,
  
  # Define heatmap legend
  heatmap_legend_param = list(
    title = "log2FC",
    title_gp = grid::gpar(
      fontsize = 9,
      fontface = "bold"
    ),
    labels_gp = grid::gpar(
      fontsize = 8
    ),
    at = c(
      mat_min,
      0,
      mat_max
    ),
    labels = round(
      c(mat_min, 0, mat_max),
      2
    ),
    border = "grey60"
  ),
  
  # Rasterize heatmap cells
  use_raster = TRUE,
  raster_quality = 2
)

# Open PDF graphics device
grDevices::cairo_pdf(
  "/home/allanca/neurodev_proj/images/htmap_total_overlap_lncrna_all_iso.pdf",
  width = 2.7,
  height = 6
)

# Draw heatmap and display legends
ComplexHeatmap::draw(
  ht,
  merge_legends = TRUE,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# Close PDF graphics device
grDevices::dev.off()


# 4. DSE heatmap for core lncRNA -----------------------------------------------
# Define original contrast names
contrast_levels <- c(
  "D04_vs_D0",
  "D09_vs_D0",
  "D37_vs_D0"
)

# Define recoded comparison order
comparison_order <- c(
  "D0_D04",
  "D0_D09",
  "D0_D37"
)

# Select lncRNA transcripts from core_df
lncrna_tx <- core_df |>
  dplyr::filter(
    transcript_type == "lncRNA",
    !is.na(transcript_name)
  ) |>
  dplyr::distinct(
    transcript_name
  )

# Retrieve gene names associated with selected lncRNA transcripts
lncrna_genes <- lncrna_tx |>
  dplyr::left_join(
    tx2gene_small |>
      dplyr::select(
        transcript_name,
        gene_name
      ) |>
      dplyr::distinct(
        transcript_name,
        .keep_all = TRUE
      ),
    by = "transcript_name"
  ) |>
  dplyr::filter(
    !is.na(gene_name),
    gene_name != ""
  ) |>
  dplyr::distinct(
    gene_name
  )

# Collect all alternative splicing events associated with the selected genes
gene_event_map <- event2tx |>
  dplyr::select(
    event_id,
    transcript_name
  ) |>
  dplyr::distinct() |>
  dplyr::inner_join(
    tx2gene_small |>
      dplyr::select(
        transcript_name,
        gene_name
      ) |>
      dplyr::distinct(
        transcript_name,
        .keep_all = TRUE
      ),
    by = "transcript_name"
  ) |>
  dplyr::filter(
    gene_name %in% lncrna_genes$gene_name
  ) |>
  dplyr::distinct(
    gene_name,
    event_id
  )

# Select the three comparisons and recode their names
dse_selected <- DSE_all |>
  dplyr::filter(
    contrast %in% contrast_levels
  ) |>
  dplyr::mutate(
    deltaPSI = as.numeric(deltaPSI),
    adj.P.Val = as.numeric(adj.P.Val),
    comparison = dplyr::recode(
      contrast,
      "D04_vs_D0" = "D0_D04",
      "D09_vs_D0" = "D0_D09",
      "D37_vs_D0" = "D0_D37"
    )
  )

# Identify events with at least one significant alteration
significant_events <- dse_selected |>
  dplyr::filter(
    !is.na(adj.P.Val),
    adj.P.Val < 0.05
  ) |>
  dplyr::distinct(
    event_id
  )

# Retain events represented in the differential splicing results
gene_event_map <- gene_event_map |>
  dplyr::semi_join(
    dse_selected |>
      dplyr::distinct(event_id),
    by = "event_id"
  )

# Collect deltaPSI values for all selected events and comparisons
heatmap_long <- gene_event_map |>
  dplyr::inner_join(
    dse_selected |>
      dplyr::select(
        event_id,
        comparison,
        deltaPSI
      ),
    by = "event_id"
  ) |>
  dplyr::group_by(
    gene_name,
    event_id,
    comparison
  ) |>
  dplyr::summarise(
    deltaPSI = if (all(is.na(deltaPSI))) {
      NA_real_
    } else {
      mean(deltaPSI, na.rm = TRUE)
    },
    .groups = "drop"
  )

# Reshape deltaPSI values into a wide format
heatmap_df <- heatmap_long |>
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = deltaPSI
  )

# Ensure all comparisons are represented
for (comparison in comparison_order) {
  
  # Add missing comparison columns when necessary
  if (!comparison %in% colnames(heatmap_df)) {
    heatmap_df[[comparison]] <- NA_real_
  }
}

# Replace missing deltaPSI values with zero
heatmap_df <- heatmap_df |>
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(comparison_order),
      ~ tidyr::replace_na(.x, 0)
    )
  )

# Preserve gene and event ordering before clustering
heatmap_df <- heatmap_df |>
  dplyr::arrange(
    gene_name,
    event_id
  ) |>
  dplyr::mutate(
    row_id = paste(
      gene_name,
      event_id,
      sep = "|||"
    )
  )

# Define gene order for row splitting
gene_order <- unique(
  heatmap_df$gene_name
)

# Convert deltaPSI values into a numeric matrix
mat <- heatmap_df |>
  dplyr::select(
    dplyr::all_of(comparison_order)
  ) |>
  as.matrix()

# Ensure numeric matrix storage
storage.mode(mat) <- "numeric"

# Assign unique gene-event identifiers to matrix rows
rownames(mat) <- heatmap_df$row_id

# Define gene groups using the same order as the matrix
gene_split <- factor(
  heatmap_df$gene_name,
  levels = gene_order
)

# Identify rows corresponding to events with significant alterations
label_idx <- which(
  heatmap_df$event_id %in% significant_events$event_id
)

# Retrieve event identifiers in matrix row order
label_names <- heatmap_df$event_id[label_idx]

# Create gene metadata annotation with black labels
gene_ha <- ComplexHeatmap::rowAnnotation(
  gene_name = ComplexHeatmap::anno_block(
    gp = grid::gpar(
      fill = NA,
      col = NA
    ),
    labels = gene_order,
    labels_gp = grid::gpar(
      fontsize = 6,
      fontface = "bold",
      col = "black"
    ),
    labels_rot = 0,
    width = grid::unit(
      22,
      "mm"
    )
  ),
  
  # Hide annotation title
  show_annotation_name = FALSE
)

# Create the gene and event annotations
if (length(label_idx) > 0) {
  
  # Define both annotations in a single rowAnnotation object
  right_ha <- ComplexHeatmap::rowAnnotation(
    
    # Group rows by gene name using horizontal labels without borders
    gene_name = ComplexHeatmap::anno_block(
      labels = gene_order,
      labels_rot = 0,
      labels_gp = grid::gpar(
        fontsize = 6,
        fontface = "bold",
        col = "black"
      ),
      width = grid::unit(
        22,
        "mm"
      )
    ),
    
    # Highlight events with at least one significant alteration
    event_id = ComplexHeatmap::anno_mark(
      at = label_idx,
      labels = label_names,
      which = "row",
      side = "right",
      labels_gp = grid::gpar(
        fontsize = 5,
        fontface = "bold"
      ),
      link_width = grid::unit(
        3,
        "mm"
      ),
      padding = grid::unit(
        0.5,
        "mm"
      )
    ),
    
    # Hide annotation titles
    show_annotation_name = FALSE
  )
  
} else {
  
  # Retain only gene labels when no significant events are available
  right_ha <- ComplexHeatmap::rowAnnotation(
    gene_name = ComplexHeatmap::anno_block(
      labels = gene_order,
      labels_gp = grid::gpar(
        fontsize = 6,
        fontface = "bold",
        col = "black"
      ),
      width = grid::unit(
        22,
        "mm"
      )
    ),
    show_annotation_name = FALSE
  )
}

# Retrieve maximum absolute deltaPSI value
mat_lim <- max(
  abs(mat),
  na.rm = TRUE
)

# Avoid zero or non-finite color scale limits
if (!is.finite(mat_lim) || mat_lim == 0) {
  mat_lim <- 1e-6
}

# Create symmetric color scale centered at zero
col_fun <- circlize::colorRamp2(
  c(
    -mat_lim,
    0,
    mat_lim
  ),
  c(
    "#4575b4",
    "white",
    "#d73027"
  )
)

# Create the differential splicing heatmap
ht <- ComplexHeatmap::Heatmap(
  mat,
  
  # Define heatmap name and color scale
  name = "deltaPSI",
  col = col_fun,
  
  # Add gene and significant event annotations
  right_annotation = right_ha,
  
  # Split rows by gene
  row_split = gene_split,
  
  # Perform hierarchical clustering independently within each gene
  cluster_rows = TRUE,
  cluster_row_slices = FALSE,
  
  # Preserve predefined comparison order
  cluster_columns = FALSE,
  
  # Display row dendrograms
  show_row_dend = TRUE,
  
  # Hide column dendrogram
  show_column_dend = FALSE,
  
  # Hide individual event row names
  show_row_names = FALSE,
  
  # Display comparison names
  show_column_names = TRUE,
  
  # Define comparison label typography
  column_names_gp = grid::gpar(
    fontsize = 9,
    fontface = "bold"
  ),
  
  # Define comparison label position
  column_names_side = "bottom",
  
  # Define row clustering distance
  clustering_distance_rows = "euclidean",
  
  # Define row clustering method
  clustering_method_rows = "ward.D2",
  
  # Remove unnecessary titles
  row_title = NULL,
  column_title = NULL,
  
  # Define cell borders
  rect_gp = grid::gpar(
    col = "white",
    lwd = 0.3
  ),
  
  # Define heatmap legend
  heatmap_legend_param = list(
    title = expression(Delta*PSI),
    title_gp = grid::gpar(
      fontsize = 9,
      fontface = "bold"
    ),
    labels_gp = grid::gpar(
      fontsize = 8
    ),
    at = c(
      -mat_lim,
      0,
      mat_lim
    ),
    labels = round(
      c(-mat_lim, 0, mat_lim),
      2
    ),
    border = "grey60"
  ),
  
  # Rasterize heatmap cells
  use_raster = TRUE,
  raster_quality = 2
)

# Open PDF graphics device
grDevices::cairo_pdf(
  "/home/allanca/neurodev_proj/images/htmap_total_overlap_DSE_lncrna.pdf",
  width = 6.7,
  height = 6
)

# Draw heatmap and display legends
ComplexHeatmap::draw(
  ht,
  merge_legends = TRUE,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# Close PDF graphics device
grDevices::dev.off()
