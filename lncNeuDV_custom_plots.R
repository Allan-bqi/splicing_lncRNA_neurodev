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
library(GenomicRanges)
library(IRanges)
library(GenomicAlignments)
library(Rsamtools)
library(Gviz)
library(GenomicFeatures)


# 1. Define inputs -------------------------------------------------------------
# Reading metadata
meta_df <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv"
) |>
  dplyr::select(Run, cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()

# GENCODE annotation
gtf_file <- "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz"

# STAR BAM directory
bam_dir <- "/data/mendel/allanca/neurodev_proj/GSE249035/star_out"

# Gene of interest
gene_of_interest <- "ENSG00000248605"

# Representative samples
bam_files <- c(
  D0  = "SRR27002418",
  D04 = "SRR27002394",
  D09 = "SRR27002376",
  D37 = "SRR27002364"
)


# Import GTF annotation
gtf <- rtracklayer::import(gtf_file)

# Extract all features from the gene
gene_gtf <- gtf[
  gtf$gene_name == gene_of_interest &
    gtf$type == "exon"
]

# Check number of isoforms
length(unique(gene_gtf$transcript_id))


# 2. Extract gene coordinates --------------------------------------------------
# Chromosome
chr <- as.character(GenomeInfoDb::seqnames(gene_gtf)[1])

# Extreme coordinates
gene_start <- min(GenomicRanges::start(gene_gtf))
gene_end <- max(GenomicRanges::end(gene_gtf))


# Add flanking region
flank <- 5000
region_start <- gene_start - flank
region_end <- gene_end + flank


# Check strand
unique(as.character(GenomicRanges::strand(gene_gtf)))


# 3. Create BAM alignment tracks -----------------------------------------------
# Create one AlignmentsTrack for each representative sample.
# Unlike DataTrack, AlignmentsTrack reads the BAM file directly,
# computes coverage on the fly, and displays the individual aligned reads.
alignment_tracks <- lapply(names(bam_files), function(stage){
  
  # Retrieve the run accession corresponding to the developmental stage.
  run <- bam_files[[stage]]
  
  # Define the full path to the coordinate-sorted BAM file produced by STAR.
  bam_file <- file.path(
    bam_dir,
    run,
    paste0(run,
    "_Aligned.sortedByCoord.out.bam")
  )
  
  # Verify that the BAM file exists.
  if(!base::file.exists(bam_file)){
    base::stop(
      paste(
        "Missing BAM file:",
        bam_file
      )
    )
  }
  
  # Create the AlignmentsTrack.
  Gviz::AlignmentsTrack(
    range = bam_file,
    genome = "hg38",
    chromosome = chr,
    
    # Change to TRUE if your libraries are paired-end.
    isPaired = FALSE,
    
    # Track label.
    name = stage
  )
  
})

# Store the developmental stages as list names.
base::names(alignment_tracks) <- base::names(bam_files)

# Define one color per developmental stage.
stage_colors <- c(
  D0  = "#4E79A7",
  D04 = "#59A14F",
  D09 = "#F28E2B",
  D37 = "#E15759"
)

# Apply display parameters to each alignment track.
for(i in seq_along(alignment_tracks)){
  stage <- names(alignment_tracks)[i]
  Gviz::displayPars(alignment_tracks[[i]]) <- list(
    coverageHeight = 0.20,
    minCoverageHeight = 0,
    min.height = 0,
    stackHeight = 0.75,
    type = "coverage",
    fill = stage_colors[stage],
    col.histogram = stage_colors[stage],
    col = stage_colors[stage]
  )
}


# 4. Create transcript model ---------------------------------------------
# Remove Ensembl version numbers.
gene_gtf$gene_id <- base::sub(
  "\\..*$",
  "",
  gene_gtf$gene_id
)

gene_gtf$transcript_id <- base::sub(
  "\\..*$",
  "",
  gene_gtf$transcript_id
)

# Keep exon annotations only.
gene_gtf <- gene_gtf[
  gene_gtf$type == "exon"
]

# Create GeneRegionTrack
gene_track <- Gviz::GeneRegionTrack(
  gene_gtf,
  genome = "hg38",
  chromosome = chr,
  name = "exons",
  transcriptAnnotation = "symbol",
  collapseTranscripts = "meta",
  mergeGroups = TRUE,
  shape = "smallArrow",
  showId = T,
  stacking = "dense",
  fill = "#C3C49E",
  col = "#C3C49E"
)


# 5. Plotting ------------------------------------------------------------
# Allow chromosome names that are not standard UCSC chromosomes.
options(
  ucscChromosomeNames = FALSE
)

# Chromosome ideogram.
ideo_track <- Gviz::IdeogramTrack(
  genome = "hg38",
  chromosome = chr
)

# Genome coordinate axis.
axis_track <- Gviz::GenomeAxisTrack()

# Open PDF device
pdf(
  file = paste0(
    "/home/allanca/neurodev_proj/images/coverage_",
    gene_of_interest,
    ".pdf"
  ),
  width = 4,
  height = 3
)

# Plot
Gviz::plotTracks(
  c(
    list(ideo_track),
    list(axis_track),
    alignment_tracks,
    list(gene_track)
  ),
  chromosome = chr,
  type = "coverage",
  from = region_start,
  to = region_end,
  #background.title = "white",
  col.title = "black",
  cex.title = 0.8,
  cex.axis = 0.8,
  transcriptAnnotation = "transcript_name",
  sizes = c(
    0.15,
    0.3,
    0.2,
    0.2,
    0.2,
    0.2,
    0.15
  )
)

# Close PDF device
dev.off()


# 6. Plot transcript isoforms with ggtranscript -------------------------------
# Convert the exon annotation to a data frame
gene_exons <- as.data.frame(gene_gtf)

# Keep the columns required by ggtranscript
gene_exons <- gene_exons |>
  dplyr::select(
    seqnames,
    start,
    end,
    strand,
    gene_name,
    transcript_name,
    transcript_id,
    transcript_type,
    type
  )

# Keep only exons
gene_exons <- gene_exons |>
  dplyr::filter(type == "exon")

# Remove transcript version numbers
gene_exons$transcript_id <- base::sub(
  "\\..*$",
  "",
  gene_exons$transcript_id
)

# Replace missing transcript names by transcript IDs
gene_exons$transcript_name[
  is.na(gene_exons$transcript_name)
] <- gene_exons$transcript_id[
  is.na(gene_exons$transcript_name)
]

# Order transcripts by genomic exon length
transcript_order <- gene_exons |>
  dplyr::group_by(transcript_name) |>
  dplyr::summarise(
    transcript_length = sum(end - start + 1),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(transcript_length)
  )

# Set transcript order
gene_exons$transcript_name <- factor(
  gene_exons$transcript_name,
  levels = rev(transcript_order$transcript_name)
)

# Generate introns from exon coordinates
gene_introns <- ggtranscript::to_intron(
  gene_exons,
  "transcript_name"
)

# Shorten gaps between exons
gene_rescaled <- ggtranscript::shorten_gaps(
  exons = gene_exons,
  introns = gene_introns,
  group_var = "transcript_name"
)

# Separate exons and introns
gene_rescaled_exons <- gene_rescaled |>
  dplyr::filter(type == "exon")

gene_rescaled_introns <- gene_rescaled |>
  dplyr::filter(type == "intron")

# Get chromosome name
chr <- unique(as.character(gene_rescaled_exons$seqnames))

# Check that only one chromosome is present
if (length(chr) != 1) {
  stop("More than one chromosome is present in gene_rescaled_exons.")
}

# Plot transcript models
p_isoforms <- ggplot2::ggplot(
  gene_rescaled_exons,
  ggplot2::aes(
    xstart = start,
    xend = end,
    y = transcript_name
  )
) +
  
  # Draw introns
  ggtranscript::geom_intron(
    data = gene_rescaled_introns,
    ggplot2::aes(
      strand = strand
    ),
    arrow.min.intron.length = 800
  ) +
  
  # Draw exons
  ggtranscript::geom_range(
    ggplot2::aes(
      fill = transcript_type
    ),
    height = 0.65
  ) +
  
  # Color transcript biotypes
  ggplot2::scale_fill_manual(
    values = c(
      "lncRNA" = "#41521F"
    )
  ) +
  
  # Labels
  ggplot2::labs(
    title = gene_of_interest,
    x = paste0(chr, " genomic position"),
    y = "Transcript",
    fill = "Transcript type"
  ) +
  
  # Publication-style theme
  ggplot2::theme_bw() +
  
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    
    axis.title = ggplot2::element_text(
      face = "bold"
    ),
    
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 8
    ),
    
    legend.title = ggplot2::element_text(
      face = "bold"
    ),
    
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# Display
p_isoforms

# Save
ggplot2::ggsave(
  filename = paste0(
    "/home/allanca/neurodev_proj/images/coverage_",
    gene_of_interest,
    "_isoforms.pdf"
  ),
  plot = p_isoforms,
  width = 4.5,
  height = 4
)


# 6.1. (Optional) Zoomed -------------------------------------------------------
# Plot transcript models.
p_isoforms_zoom <- ggplot2::ggplot(
  gene_exons,
  ggplot2::aes(
    xstart = start,
    xend = end,
    y = transcript_name
  )
) +
  
  # Draw introns.
  ggtranscript::geom_intron(
    data = gene_introns,
    ggplot2::aes(
      strand = strand
    ),
    arrow.min.intron.length = 10000
  ) +
  
  # Draw exons.
  ggtranscript::geom_range(
    ggplot2::aes(
      fill = transcript_type
    ),
    height = 0.65
  ) +
  
  # Zoom to the same genomic window used in Gviz.
  ggplot2::coord_cartesian(
    xlim = c(
      25400000,
      25450000
    )
  ) +
  
  # Color transcript biotypes.
  scale_fill_manual(
    values = c(
      "lncRNA" = "#41521F"
    )
  ) +
  
  # Labels.
  ggplot2::labs(
    title = gene_of_interest,
    x = paste0(chr, " genomic position"),
    y = "Transcript",
    fill = "Transcript type"
  ) +
  
  # Publication-style theme.
  ggplot2::theme_bw() +
  
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(
      face = "bold"
    ),
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 8
    ),
    legend.title = ggplot2::element_text(
      face = "bold"
    ),
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# Visualize
p_isoforms_zoom

# Saving
ggsave(
  file = paste0(
    "/home/allanca/neurodev_proj/images/coverage_",
    gene_of_interest,
    "_isoforms_zoom.pdf"),
  plot = p_isoforms_zoom, 
  width = 6, 
  height = 4)


# 7. Abundance and regulation ---------------------------------------------------
# Gene of interest
gene_of_interest <- "ENSG00000248605"

# Define transcripts
tx_of_interest <- c("ENST00000726465", "ENST00000726456", "ENST00000716652", "ENST00000726463")

# Uploading DET df
DET_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Filtering
DET_filtered <- DET_full %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(!comparison %in% c("D0_D37", "D0_D09"))

# TPM table
TPM_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Adjusting
TPM_full <- column_to_rownames(TPM_full, "...1")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Reading dataframe
module_score <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_scores.csv"
)

# Reading metadata
meta_df <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv"
) |>
  dplyr::select(Run, cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()

# Filter DET table for transcripts of interest
DET_plot <- DET_filtered %>%
  dplyr::filter(transcript_name %in% tx_of_interest)

# Keep comparisons in the desired order
DET_plot <- DET_plot %>%
  dplyr::mutate(
    comparison = factor(
      comparison,
      levels = c(
        "D0_D04",
        "D04_D09",
        "D09_D37"
      )
    )
  )

# Filter TPM matrix for transcripts of interest
TPM_plot <- TPM_full[
  rownames(TPM_full) %in% tx_of_interest,
  ,
  drop = FALSE
]

# Convert TPM matrix to dataframe
TPM_plot <- TPM_plot %>%
  base::as.data.frame()

# Store transcript names as a column
TPM_plot <- tibble::rownames_to_column(
  TPM_plot,
  var = "transcript_name"
)

# Convert TPM table to long format
TPM_long <- TPM_plot %>%
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "sample",
    values_to = "TPM"
  )

# Join metadata
TPM_long <- TPM_long %>%
  dplyr::left_join(
    meta_df %>%
      dplyr::select(
        names,
        cell_type
      ),
    by = c(
      "sample" = "names"
    )
  )

# Rename cell_type column as stage
TPM_long <- TPM_long %>%
  dplyr::rename(
    stage = cell_type
  )

# Define stage order
TPM_long <- TPM_long %>%
  dplyr::mutate(
    stage = factor(
      stage,
      levels = c(
        "D0",
        "D04",
        "D09",
        "D37"
      )
    )
  )

# Calculate log2(TPM + 1)
TPM_long <- TPM_long %>%
  dplyr::mutate(
    logTPM = base::log2(TPM + 1)
  )

# Add module colors
TPM_long <- TPM_long %>%
  dplyr::left_join(
    module_score %>%
      dplyr::select(
        transcript_name,
        moduleColors
      ),
    by = "transcript_name"
  )

# Calculate mean expression and confidence interval
TPM_summary <- TPM_long %>%
  dplyr::group_by(
    transcript_name,
    moduleColors,
    stage
  ) %>%
  dplyr::summarise(
    mean_logTPM = base::mean(
      logTPM,
      na.rm = TRUE
    ),
    sd_logTPM = stats::sd(
      logTPM,
      na.rm = TRUE
    ),
    n = dplyr::n(),
    se = sd_logTPM /
      base::sqrt(n),
    CI_lower = mean_logTPM -
      1.96 * se,
    CI_upper = mean_logTPM +
      1.96 * se,
    .groups = "drop"
  )

# Keep transcript order identical everywhere
TPM_summary <- TPM_summary %>%
  dplyr::mutate(
    transcript_name = factor(
      transcript_name,
      levels = tx_of_interest
    )
  )

# Keep transcript order in long dataframe
TPM_long <- TPM_long %>%
  dplyr::mutate(
    transcript_name = factor(
      transcript_name,
      levels = tx_of_interest
    )
  )

# Keep transcript order in DET dataframe
DET_plot <- DET_plot %>%
  dplyr::mutate(
    transcript_name = factor(
      transcript_name,
      levels = tx_of_interest
    )
  )

# Create expression direction for discrete bar colors
DET_plot <- DET_plot %>%
  dplyr::mutate(
    Direction = dplyr::case_when(
      log2FC > 0 ~ "Increase",
      log2FC < 0 ~ "Decrease",
      TRUE ~ NA_character_
    )
  )

# Inspect TPM summary
head(TPM_summary)

# Inspect DET table
head(DET_plot)

# PLOTTING
# Create TPM trajectory plot
p_tpm <- ggplot2::ggplot(
  TPM_summary,
  ggplot2::aes(
    x = stage,
    y = mean_logTPM,
    group = transcript_name,
    color = moduleColors,
    fill = moduleColors
  )
) +
  
# Add 95% confidence interval
ggplot2::geom_ribbon(
  ggplot2::aes(
    ymin = CI_lower,
    ymax = CI_upper
  ),
  alpha = 0.25,
  colour = NA
) +
  
# Add transcript trajectories
ggplot2::geom_line(
  linewidth = 1
) +
  
# Add transcript points
ggplot2::geom_point(
  size = 2
) +
  
# Use WGCNA colors directly
ggplot2::scale_colour_identity(
  guide = "legend"
) +
  
# Use WGCNA colors directly
ggplot2::scale_fill_identity(
  guide = "legend"
) +
  
# Define axis labels
ggplot2::labs(
  x = NULL,
  y = expression(log[2](TPM+1)),
  colour = "Module",
  fill = "Module"
) +
  
# Publication theme
ggplot2::theme_classic() +
  
# Customize theme
ggplot2::theme(
  
  axis.text = ggplot2::element_text(
    size = 11,
    colour = "black"
  ),
  
  axis.title = ggplot2::element_text(
    size = 12
  ),
  
  legend.position = "right",
  
  legend.title = ggplot2::element_text(
    size = 11
  ),
  
  legend.text = ggplot2::element_text(
    size = 10
  )
  
)

# Create log2FC bar plot
# Create grouped log2FC bar plot
p_fc <- ggplot2::ggplot(
  DET_plot,
  ggplot2::aes(
    x = transcript_name,
    y = log2FC,
    fill = comparison
  )
) +
  
# Draw grouped bars
ggplot2::geom_col(
  position = ggplot2::position_dodge(
    width = 0.4
  ),
  width = 0.35,
  colour = "black"
) +
  
# Draw horizontal reference line
ggplot2::geom_hline(
  yintercept = 0,
  linetype = 2,
  linewidth = 0.5
) +
  
# Define comparison colors
ggplot2::scale_fill_manual(
  values = c(
    "D0_D04" = "#66808F",
    "D04_D09" = "#354E5A",
    "D09_D37" = "#172127"
  ),
  name = "Comparison"
) +
  
# Define axis labels
ggplot2::labs(
  x = NULL,
  y = expression(log[2]*FC)
) +
  
# Apply publication theme
ggplot2::theme_classic() +
  
# Customize plot appearance
ggplot2::theme(
  
  axis.text.x = ggplot2::element_text(
    angle = 45,
    hjust = 1,
    vjust = 1,
    size = 9,
    colour = "black"
  ),
  
  axis.text.y = ggplot2::element_text(
    size = 11,
    colour = "black"
  ),
  
  axis.title = ggplot2::element_text(
    size = 12
  ),
  
  legend.position = "right",
  
  legend.title = ggplot2::element_text(
    size = 11
  ),
  
  legend.text = ggplot2::element_text(
    size = 10
  )
  
)

# Combine TPM and log2FC plots
final_plot <- p_tpm /
  p_fc +
  patchwork::plot_layout(
    heights = c(2.2, 1),
    guides = "collect"
  ) &
  ggplot2::theme(
    legend.position = "right"
  )

# Display figure
base::print(final_plot)

# Saving
ggsave(
  file = paste0(
    "/home/allanca/neurodev_proj/images/coverage_",
    gene_of_interest,
    "_isoforms_line_bars.pdf"),
  plot = final_plot, 
  width = 4, 
  height = 4)


# 8. DET heatmap ---------------------------------------------------------------
# Uploading DET df
DET_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Filtering
DET_filtered <- DET_full %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(!comparison %in% c("D09_D37", "D04_D09"))

# Gene of interest
gene_of_interest <- "NR2F1-AS1"

# Filter gene
gene_df <- DET_filtered %>%
  dplyr::filter(
    gene_name == gene_of_interest
  )

# Build wide table
df_wide <- gene_df %>%
  dplyr::select(
    transcript_name,
    transcript_type,
    comparison,
    log2FC
  ) %>%
  dplyr::distinct() %>%
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = log2FC
  )

# Store transcript annotation
annotation_df <- df_wide %>%
  dplyr::select(
    transcript_name,
    transcript_type
  )

# Create expression matrix
mat <- df_wide %>%
  dplyr::select(-transcript_name, -transcript_type) %>%
  as.matrix()


# Replace missing log2FC values with 0
mat[is.na(mat)] <- 0

# Assign row names
rownames(mat) <- df_wide$transcript_name

# Replace unknown transcript types
annotation_df$transcript_type[
  !(annotation_df$transcript_type %in%
      c("protein_coding",
        "retained_intron",
        "lncRNA",
        "protein_coding_CDS_not_defined",
        "nonsense_mediated_decay"))
] <- "Others"

# Color palette
cores <- c(
  "protein_coding" = "#04F06A",
  "retained_intron" = "#F3E5CE",
  "lncRNA" = "#41521F",
  "protein_coding_CDS_not_defined" = "#6F315E",
  "nonsense_mediated_decay" = "#A882DD",
  "Others" = "#00120B"
)

# Row annotation
row_ha <- ComplexHeatmap::rowAnnotation(
  Transcript_type = annotation_df$transcript_type,
  col = list(
    Transcript_type = cores
  ),
  width = grid::unit(1, "mm"),   # thinner annotation bar
  show_annotation_name = FALSE
)

# Heatmap colors
# Determine data range
min_val <- min(mat, na.rm = TRUE)
max_val <- max(mat, na.rm = TRUE)

# Create color scale
if (min_val < 0 & max_val > 0) {
  
  # Both negative and positive values
  col_fun <- circlize::colorRamp2(
    c(min_val, 0, max_val),
    c("#4575b4", "white", "#d73027")
  )
  
} else if (min_val >= 0) {
  
  # Only positive values
  col_fun <- circlize::colorRamp2(
    c(0, max_val),
    c("white", "#d73027")
  )
  
} else if (max_val <= 0) {
  
  # Only negative values
  col_fun <- circlize::colorRamp2(
    c(min_val, 0),
    c("#4575b4", "white")
  )
  
} else {
  
  # Fallback (all zeros)
  col_fun <- circlize::colorRamp2(
    c(0, 1),
    c("white", "white")
  )
  
}

# Save heatmap
pdf(
  paste0(
    "/home/allanca/neurodev_proj/images/",
    gene_of_interest,
    "_DET_heatmap.pdf"
  ),
  width = 5,
  height = max(4, nrow(mat) * 0.35)
)

cell_size <- 5  # mm

ComplexHeatmap::Heatmap(
  mat,
  name = "log2FC",
  
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  left_annotation = row_ha,
  
  col = col_fun,
  
  border = TRUE,
  rect_gp = grid::gpar(col = "gray20"),
  
  width = grid::unit(ncol(mat) * cell_size, "mm"),
  height = grid::unit(nrow(mat) * cell_size, "mm"),
  
  row_names_gp = grid::gpar(fontsize = 8),
  column_names_gp = grid::gpar(fontsize = 10),
  
  show_row_names = TRUE,
  show_column_names = TRUE,
  
  heatmap_legend_param = list(
    title = "log2FC"
  )
)

dev.off()


# 9. Transcript structure comparison with reference ----------------------------
# Uploading DET df
DET_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Filtering
DET_filtered <- DET_full %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(!comparison %in% c("D09_D37", "D04_D09"))

# Gene of interest
gene_of_interest <- "NR2F1-AS1"

# Reference transcript
ref_tx <- "NR2F1-AS1-244"

# Keep only transcripts present in DET_filtered
det_tx <- DET_filtered %>%
  dplyr::filter(
    gene_name == gene_of_interest
  ) %>%
  dplyr::pull(transcript_name) %>%
  unique()

# Keep the reference transcript even if it is not in DET_filtered
det_tx <- unique(c(ref_tx, det_tx))

# GENCODE annotation
gtf_file <- "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz"

# Import GTF annotation
gtf <- rtracklayer::import(gtf_file)

# Extract all features from the gene
gene_gtf <- gtf[
  gtf$gene_name == gene_of_interest &
    gtf$type == "exon"
]

# Remove Ensembl version numbers.
gene_gtf$gene_id <- base::sub(
  "\\..*$",
  "",
  gene_gtf$gene_id
)

gene_gtf$transcript_id <- base::sub(
  "\\..*$",
  "",
  gene_gtf$transcript_id
)

# Keep exon annotations only.
gene_gtf <- gene_gtf[
  gene_gtf$type == "exon"
]

# Convert the exon annotation to a data frame.
gene_exons <- as.data.frame(gene_gtf)

# Filtering transcripts
gene_exons <- gene_exons %>%
  dplyr::filter(
    transcript_name %in% det_tx
  )

# Keep only the columns required by ggtranscript.
gene_exons <- gene_exons |>
  dplyr::select(
    seqnames,
    start,
    end,
    strand,
    gene_name,
    transcript_name,
    transcript_id,
    transcript_type
  )

# Remove transcript version numbers.
gene_exons$transcript_id <- base::sub(
  "\\..*$",
  "",
  gene_exons$transcript_id
)

# # Replace missing transcript names by transcript IDs.
# gene_exons$transcript_name[
#   is.na(gene_exons$transcript_name)
# ] <- gene_exons$transcript_id[
#   is.na(gene_exons$transcript_name)
# ]

# Manual transcript order (top to bottom)
tx_order <- c(
  "NR2F1-AS1-223",
  "NR2F1-AS1-244",
  "NR2F1-AS1-229",
  "NR2F1-AS1-276",
  "NR2F1-AS1-206",
  "NR2F1-AS1-224",
  "NR2F1-AS1-247",
  "NR2F1-AS1-270",
  "NR2F1-AS1-287",
  "NR2F1-AS1-263",
  "NR2F1-AS1-246",
  "NR2F1-AS1-264",
  "NR2F1-AS1-209",
  "NR2F1-AS1-275",
  "NR2F1-AS1-278",
  "NR2F1-AS1-240",
  "NR2F1-AS1-253",
  "NR2F1-AS1-208",
  "NR2F1-AS1-290",
  "NR2F1-AS1-245",
  "NR2F1-AS1-274",
  "NR2F1-AS1-214",
  "NR2F1-AS1-226",
  "NR2F1-AS1-277",
  "NR2F1-AS1-251",
  "NR2F1-AS1-273",
  "NR2F1-AS1-219",
  "NR2F1-AS1-250",
  "NR2F1-AS1-212"
)

# Apply manual order
gene_exons$transcript_name <- factor(
  gene_exons$transcript_name,
  levels = rev(tx_order)
)

# Generate introns first
gene_introns <- ggtranscript::to_intron(
  gene_exons,
  group_var = "transcript_name"
)

# Compress introns
shortened <- ggtranscript::shorten_gaps(
  exons = gene_exons,
  introns = gene_introns,
  group_var = "transcript_name"
)

# Separate exons and introns
gene_exons <- shortened %>%
  dplyr::filter(type == "exon")

gene_introns <- shortened %>%
  dplyr::filter(type == "intron")

# Reference transcript
reference_exons <- gene_exons %>%
  dplyr::filter(transcript_name == ref_tx)

if (nrow(reference_exons) == 0) {
  stop("Reference transcript not found.")
}

# Identify regions shared with and different from the reference
diff_exons <- ggtranscript::to_diff(
  exons = gene_exons,
  ref_exons = reference_exons,
  group_var = "transcript_name"
)

# Reference transcript structure
reference_plot <- gene_exons %>%
  dplyr::filter(
    transcript_name == ref_tx
  )

# Plot transcript models.
p_isoforms <- ggplot2::ggplot() +
  
  ## Introns
  ggtranscript::geom_intron(
    data = gene_introns,
    ggplot2::aes(
      xstart = start,
      xend = end,
      y = transcript_name,
      strand = strand
    ),
    arrow.min.intron.length = 1000
  ) +
  
  ## Reference transcript complete structure
  ggtranscript::geom_range(
    data = reference_plot,
    ggplot2::aes(
      xstart = start,
      xend = end,
      y = transcript_name
    ),
    fill = "grey80",
    height = 0.6,
    colour = "black"
  ) +
  
  ## Differences relative to reference
  ggtranscript::geom_range(
    data = diff_exons,
    ggplot2::aes(
      xstart = start,
      xend = end,
      y = transcript_name,
      fill = diff_type
    ),
    height = 0.6,
    alpha = 0.8,
    colour = "black"
  ) +
  
  ggplot2::scale_fill_manual(
    values = c(
      "in_ref" = "grey80",
      "not_in_ref" = "#380036"
    ),
    labels = c(
      "in_ref" = "In reference",
      "not_in_ref" = "Not in reference"
    ),
    name = NULL
  ) +
  
  ggplot2::labs(
    title = paste0(
      gene_of_interest,
      "\nReference transcript: ",
      ref_tx
    ),
    x = "Compressed transcript coordinates",
    y = NULL
  ) +
  
  ggplot2::theme_bw() +
  
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(face = "bold"),
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 8
    ),
    legend.position = "top",
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# Display the figure.
p_isoforms

# Saving
ggsave(
  file = paste0(
    "/home/allanca/neurodev_proj/images/",
    gene_of_interest,
    "_tx_comparison.pdf"),
  plot = p_isoforms, 
  width = 5, 
  height = 7)


# 10. Comparison of two isoforms -----------------------------------------------
# Gene of interest
gene_of_interest <- "SNHG4"

# Two transcripts to compare
tx1 <- "SNHG4-202"
tx2 <- "SNHG4-209"

# Keep only the two transcripts of interest
det_tx <- c(
  tx1,
  tx2
)

# GENCODE annotation
gtf_file <- "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz"

# Import GTF annotation
gtf <- rtracklayer::import(gtf_file)

# Extract all features from the gene
gene_gtf <- gtf[
  gtf$gene_name == gene_of_interest &
    gtf$type == "exon"
]

# Remove Ensembl version numbers.
gene_gtf$gene_id <- base::sub(
  "\\..*$",
  "",
  gene_gtf$gene_id
)

gene_gtf$transcript_id <- base::sub(
  "\\..*$",
  "",
  gene_gtf$transcript_id
)

# Keep exon annotations only.
gene_gtf <- gene_gtf[
  gene_gtf$type == "exon"
]

# Convert the exon annotation to a data frame.
gene_exons <- as.data.frame(gene_gtf)

# Filtering transcripts
gene_exons <- gene_exons %>%
  dplyr::filter(
    transcript_name %in% det_tx
  )

# Top transcript first
gene_exons$transcript_name <- factor(
  gene_exons$transcript_name,
  levels = c(
    tx1,
    tx2
  )
)

# Generate introns
gene_introns <- ggtranscript::to_intron(
  gene_exons,
  group_var = "transcript_name"
)

# Compress introns
shortened <- ggtranscript::shorten_gaps(
  exons = gene_exons,
  introns = gene_introns,
  group_var = "transcript_name"
)

# Define exons
gene_exons <- shortened %>%
  dplyr::filter(type == "exon")

# Define introns
gene_introns <- shortened %>%
  dplyr::filter(type == "intron")

# Plotting data
plot_exons <- gene_exons %>%
  dplyr::mutate(
    transcript = transcript_name,
    y = gene_of_interest
  )

plot_introns <- gene_introns %>%
  dplyr::mutate(
    transcript = transcript_name,
    y = gene_of_interest
  )

# Plot
p_isoforms <- ggplot2::ggplot() +
  
  ## Shared intron line
  ggtranscript::geom_intron(
    data = plot_introns,
    ggplot2::aes(
      xstart = start,
      xend = end,
      y = y,
      strand = strand
    ),
    arrow.min.intron.length = 300
  ) +
  
  ## Upper transcript
  ggtranscript::geom_half_range(
    data = dplyr::filter(
      plot_exons,
      transcript == tx1
    ),
    ggplot2::aes(
      xstart = start,
      xend = end,
      y = y,
      fill = tx1
    ),
    range.orientation = "top",
    height = 0.5,
    colour = "black"
  ) +
  
  ## Lower transcript
  ggtranscript::geom_half_range(
    data = dplyr::filter(
      plot_exons,
      transcript == tx2
    ),
    ggplot2::aes(
      xstart = start,
      xend = end,
      y = y,
      fill = tx2
    ),
    range.orientation = "bottom",
    height = 0.5,
    colour = "black"
  ) +
  
  ggplot2::scale_fill_manual(
    values = stats::setNames(
      c("#26C485", "#A3E7FC"),
      c(tx1, tx2)
    ),
    name = NULL
  ) +
  
  ggplot2::labs(
    title = paste0(
      gene_of_interest,
      "\n",
      tx1,
      " vs ",
      tx2
    ),
    x = "Compressed transcript coordinates",
    y = NULL
  ) +
  
  ggplot2::theme_bw() +
  
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(face = "bold"),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    legend.position = "top",
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# Visualize
p_isoforms

# Saving
ggsave(
  file = paste0(
    "/home/allanca/neurodev_proj/images/",
    gene_of_interest,
    "_tx_comparison.pdf"),
  plot = p_isoforms, 
  width = 4, 
  height = 2)


# 11. Proteomic and transcriptomic DE ------------------------------------------
# Gene of interest
genes_of_interest <- c("CDC25C", "CTNNA1", "ECSCR", "ETF1", "HSPA9", "SPATA24",
                       "UBE2D2", "SIL1")

# Upload files
DEG_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_edgeR_full.csv")
MSV87961_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/MSV000087961_DEG_all.csv")
PXD056356_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/PXD056356_MSV000095985_DEG_all.csv")

# Filtering
DEG_filtered <- DEG_full %>%
  dplyr::filter(FDR < 0.05)

MSV87961_filtered <- MSV87961_full %>%
  dplyr::filter(FDR < 0.05)

PXD056356_filtered <- PXD056356_full %>%
  dplyr::filter(FDR < 0.05)

# Extract significant genes of interest from transcriptomic results
DEG_interest <-
  DEG_filtered %>%
  dplyr::filter(
    gene_name %in% genes_of_interest
  ) %>%
  dplyr::select(
    gene_name,
    logFC_per_day
  ) %>%
  dplyr::rename(
    RNA = logFC_per_day
  )

# Extract significant genes of interest from MSV000087961 results
MSV87961_interest <-
  MSV87961_filtered %>%
  dplyr::filter(
    gene_name %in% genes_of_interest
  ) %>%
  dplyr::select(
    gene_name,
    log2FC_per_day
  ) %>%
  dplyr::rename(
    MSV087961 = log2FC_per_day
  )

# Extract significant genes of interest from PXD056356 results
PXD056356_interest <-
  PXD056356_filtered %>%
  dplyr::filter(
    gene_name %in% genes_of_interest
  ) %>%
  dplyr::select(
    gene_name,
    log2FC_per_day
  ) %>%
  dplyr::rename(
    MSV095985 = log2FC_per_day
  )

# Create dataframe containing all genes of interest
heatmap_df <-
  tibble::tibble(
    gene_name = genes_of_interest
  ) %>%
  dplyr::left_join(
    DEG_interest,
    by = "gene_name"
  ) %>%
  dplyr::left_join(
    MSV87961_interest,
    by = "gene_name"
  ) %>%
  dplyr::left_join(
    PXD056356_interest,
    by = "gene_name"
  )

# Display combined dataframe
heatmap_df

# Replace NA values with zero
heatmap_df <-
  heatmap_df %>%
  dplyr::mutate(
    dplyr::across(
      -gene_name,
      ~ tidyr::replace_na(
        .x,
        0
      )
    )
  )

# Convert log2FC values to a numeric matrix
mat <-
  heatmap_df %>%
  tibble::column_to_rownames(
    "gene_name"
  ) %>%
  as.matrix()

# Ensure matrix values are numeric
storage.mode(mat) <- "numeric"

# Determine the maximum absolute log2FC value
max_abs_val <-
  max(
    abs(mat),
    na.rm = TRUE
  )


# Create symmetric blue-white-red color scale around zero
col_fun <-
  circlize::colorRamp2(
    c(
      -max_abs_val,
      0,
      max_abs_val
    ),
    c(
      "#4575b4",
      "white",
      "#d73027"
    )
  )

# Define output path
heatmap_file <-
  "/home/allanca/neurodev_proj/images/SNHG4_targets_RNA_protein.pdf"

# Open PDF device
grDevices::pdf(
  heatmap_file,
  width = 5,
  height = max(
    4,
    nrow(mat) * 0.35
  )
)

# Define heatmap cell size
cell_size <- 5

# Generate heatmap
ComplexHeatmap::Heatmap(
  mat,
  name = "log2FC",
  
  # Keep genes in the predefined order
  cluster_rows = T,
  
  # Keep datasets in the predefined order
  cluster_columns = T,
  
  # Use custom log2FC color scale
  col = col_fun,
  
  # Add borders around cells
  border = TRUE,
  
  # Define cell border color
  rect_gp = grid::gpar(
    col = "gray20"
  ),
  
  # Define heatmap width
  width = grid::unit(
    ncol(mat) * cell_size,
    "mm"
  ),
  
  # Define heatmap height
  height = grid::unit(
    nrow(mat) * cell_size,
    "mm"
  ),
  
  # Define row-name font size
  row_names_gp = grid::gpar(
    fontsize = 8
  ),
  
  # Define column-name font size
  column_names_gp = grid::gpar(
    fontsize = 10
  ),
  
  # Display row names
  show_row_names = TRUE,
  
  # Display column names
  show_column_names = TRUE,
  
  # Define heatmap legend
  heatmap_legend_param = list(
    title = "log2FC"
  )
)

# Close PDF device
grDevices::dev.off()


