#remotes::install_github("luciorq/isoformic")
#BiocManager::install("fishpond")
#BiocManager::install("tximport")
#BiocManager::install("tximeta")
#BiocManager::install("DESeq2")
#BiocManager::install("DEGreport")
#install.packages("remotes")
#install.packages("BiocManager")
#install.packages("pheatmap")
#install.packages("Hmisc")
#install.packages("pdftools")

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
library(GenomicRanges)
library(IRanges)
library(ggthemes)
library(Hmisc)
library(DEGreport)
library(pdftools)
library(ggrastr)
library(ggrepel)
library(patchwork)
library(forcats)
library(scales)


# 1. Preparing files -----------------------------------------------------------
# Define the main project directories
data_path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035"

# Define the RNA-seq metadata directory
meta_path <- "/home/allanca/neurodev_proj/neurodev_meta"

# Define the reference annotation directory
annotation_path <- "/home/allanca/data-raw"

# Define the proteomics directory
proteomics_path <- file.path(data_path, "proteomics")

# Define the SUPPA2 directory
psi_dir <- "/home/allanca/neurodev_proj/suppa2/psi"

# Load the differential transcript expression results
DET_full_df <- readr::read_csv(
  file.path(data_path, "DET_tables/DET_full_df.csv")
)

# Load the transcript abundance matrix
tx_abundance <- readr::read_csv(
  file.path(data_path, "tx_norm_counts.csv")
)

# Load the prioritized lncRNA transcript table
lncRNA_prioritized <- readr::read_csv(
  file.path(data_path, "overlap_tables/transcripts_shared_all_3_phases.csv")
)

# Load the WGCNA transcript assignments
module_transcripts <- readr::read_csv(
  file.path(data_path, "module_transcripts.csv")
)

# Load the WGCNA module scores
module_scores <- readr::read_csv(
  file.path(data_path, "module_scores.csv")
)

# Load the RNA-seq sample metadata
rna_sample_metadata <- readr::read_csv(
  file.path(meta_path, "metadata_adj.csv")
)

# Load the transcript-to-gene dictionary
tx2gene <- isoformic::make_tx_to_gene(
  file_path = file.path(annotation_path, "gencode.v48.transcripts.fa.gz"),
  file_type = "fasta"
)

# Load the GENCODE annotation
gencode_gtf <- rtracklayer::import(
  file.path(annotation_path, "gencode.v48.annotation.gtf.gz")
)

# Load the complete SUPPA2 differential splicing results
DSE_all <- readr::read_csv(
  "/home/allanca/neurodev_proj/suppa2/DSE_all.csv"
)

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

# Load event to transcript mapping
event2tx <- read_csv(
  "/home/allanca/neurodev_proj/suppa2/event_mapping.csv"
  )

# Load the proteomics sample metadata
proteomics_sample_metadata <- read.csv(
  file.path(proteomics_path, "SAMPLE_METADATA_ALL.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Load the MSV000087961 protein abundance matrix
msv87961 <- read.csv(
  file.path(
    proteomics_path,
    "MSV000087961_GENE_NATIVE_LOG2_MEDIAN_MATRIX.csv"
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Load the PXD056356 / MSV000095985 protein abundance matrix
pxd056356 <- read.csv(
  file.path(
    proteomics_path,
    "PXD056356_MSV000095985_GENE_NATIVE_LOG2_MEDIAN_MATRIX.csv"
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Load the complete MSV000087961 differential abundance results
msv87961_results <- read.csv(
  file.path(proteomics_path, "MSV000087961_DEG_all.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Load the complete PXD056356 differential abundance results
pxd056356_results <- read.csv(
  file.path(proteomics_path, "PXD056356_MSV000095985_DEG_all.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# 2. Inspecting the input objects ----------------------------------------------
# Define a function to inspect dataframes
inspect_input <- function(x, object_name, n = 6) {
  
  cat("\n\n========================================\n")
  cat("OBJECT:", object_name, "\n")
  cat("========================================\n")
  
  cat("\nDimensions:\n")
  print(dim(x))
  
  cat("\nColumn names:\n")
  print(colnames(x))
  
  cat("\nFirst rows:\n")
  print(utils::head(x, n))
  
}

# Inspect differential transcript expression
inspect_input(DET_full_df, "DET_full_df")

# Inspect transcript abundance
inspect_input(tx_abundance, "tx_abundance")

# Inspect prioritized lncRNAs
inspect_input(lncRNA_prioritized, "lncRNA_prioritized")

# Inspect WGCNA module assignments
inspect_input(module_transcripts, "module_transcripts")

# Inspect WGCNA module scores
inspect_input(module_scores, "module_scores")

# Inspect RNA-seq sample metadata
inspect_input(rna_sample_metadata, "rna_sample_metadata")

# Inspect transcript-to-gene dictionary
inspect_input(tx2gene, "tx2gene")

# Inspect the first rows of the GENCODE annotation
inspect_input(as.data.frame(gencode_gtf), "gencode_gtf")

# Inspect differential splicing results
inspect_input(DSE_all, "DSE_all")

# Inspect each raw PSI matrix
for (event_type in names(psi_list)) {
  inspect_input(
    psi_list[[event_type]],
    paste0("PSI_", event_type)
  )
}

# Inspect proteomics sample metadata
inspect_input(
  proteomics_sample_metadata,
  "proteomics_sample_metadata"
)

# Inspect MSV000087961 abundance matrix
inspect_input(msv87961, "msv87961")

# Inspect PXD056356 abundance matrix
inspect_input(pxd056356, "pxd056356")

# Inspect MSV000087961 differential abundance results
inspect_input(msv87961_results, "msv87961_results")

# Inspect PXD056356 differential abundance results
inspect_input(pxd056356_results, "pxd056356_results")


# 3. Check sample identifiers --------------------------------------------------
# Display RNA-seq sample identifiers
cat("\nRNA-seq sample identifiers:\n")
print(rna_sample_metadata)

# Display proteomics sample identifiers
cat("\nProteomics sample identifiers:\n")
print(proteomics_sample_metadata)

# Display PSI event types detected
cat("\nPSI event types:\n")
print(names(psi_list))

# Display the number of samples in each PSI matrix
cat("\nNumber of columns in each PSI matrix:\n")
print(
  vapply(
    psi_list,
    ncol,
    integer(1)
  )
)


# 4. Inventory input files -----------------------------------------------------
# List the files available in the proteomics directory
proteomics_files <- list.files(
  proteomics_path,
  full.names = TRUE,
  recursive = FALSE
)

# Display the proteomics files
print(proteomics_files)

# List the raw PSI files
print(psi_files)


# 5. Define the analysis paths and parameters ----------------------------------
# Define the output directory
output_path <- file.path(data_path, "cis_lncrna_analysis")

# Create the output directory if necessary
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# Define the maximum distance used to identify local candidate genes
cis_window <- 1e6

# Define the significance threshold for differential splicing
dse_fdr_cutoff <- 0.05

# Define the minimum number of observations for correlation analyses
min_n_correlation <- 15


# 6. Prepare prioritized lncRNA transcripts ------------------------------------
# Retain only prioritized lncRNA transcripts
lncrna_candidates <- lncRNA_prioritized |>
  dplyr::filter(transcript_type == "lncRNA") |>
  dplyr::distinct(transcript_name, direction)

# Map prioritized transcript names to GENCODE transcript and gene identifiers
lncrna_candidates <- lncrna_candidates |>
  dplyr::left_join(
    tx2gene |>
      dplyr::select(
        transcript_name,
        transcript_id,
        gene_id,
        gene_name,
        transcript_type
      ) |>
      dplyr::distinct(),
    by = "transcript_name"
  ) |>
  dplyr::filter(!is.na(gene_id))

# Inspect the number of prioritized lncRNA transcripts
cat("Prioritized lncRNA transcripts:", nrow(lncrna_candidates), "\n")

# Inspect the number of unique lncRNA genes
cat(
  "Unique lncRNA genes:",
  dplyr::n_distinct(lncrna_candidates$gene_id),
  "\n"
)


# 7. Extract transcript coordinates from GENCODE -------------------------------
# Extract transcript-level annotations from the GTF
transcript_annotation <- as.data.frame(
  gencode_gtf[gencode_gtf$type == "transcript"]
) |>
  dplyr::select(
    seqnames,
    start,
    end,
    strand,
    gene_id,
    gene_name,
    gene_type,
    transcript_id,
    transcript_name,
    transcript_type
  ) |>
  dplyr::distinct()

# Add transcript coordinates to the prioritized lncRNAs
lncrna_coordinates <- lncrna_candidates |>
  dplyr::left_join(
    transcript_annotation,
    by = c(
      "transcript_id",
      "gene_id",
      "transcript_name"
    ),
    suffix = c("", "_gtf")
  ) |>
  dplyr::filter(!is.na(start), !is.na(end))

# Calculate the transcription start site for each lncRNA transcript
lncrna_coordinates <- lncrna_coordinates |>
  dplyr::mutate(
    lncRNA_TSS = dplyr::if_else(
      strand == "+",
      start,
      end
    )
  )

# Remove duplicated transcript annotations
lncrna_coordinates <- lncrna_coordinates |>
  dplyr::distinct(
    transcript_name,
    transcript_id,
    gene_id,
    .keep_all = TRUE
  )


# 8. Extract protein-coding gene coordinates -----------------------------------
# Extract gene-level annotations from the GTF
protein_coding_genes <- as.data.frame(
  gencode_gtf[
    gencode_gtf$type == "gene" &
      gencode_gtf$gene_type == "protein_coding"
  ]
) |>
  dplyr::select(
    seqnames,
    start,
    end,
    strand,
    gene_id,
    gene_name,
    gene_type
  ) |>
  dplyr::distinct(gene_id, .keep_all = TRUE)

# Calculate the transcription start site of each protein-coding gene
protein_coding_genes <- protein_coding_genes |>
  dplyr::mutate(
    target_TSS = dplyr::if_else(
      strand == "+",
      start,
      end
    )
  )


# 9. Construct genomic ranges --------------------------------------------------
# Create genomic ranges for prioritized lncRNA transcripts
lncrna_gr <- GenomicRanges::GRanges(
  seqnames = lncrna_coordinates$seqnames,
  ranges = IRanges::IRanges(
    start = lncrna_coordinates$start,
    end = lncrna_coordinates$end
  ),
  strand = lncrna_coordinates$strand
)

# Expand lncRNA transcript ranges by the selected cis window
lncrna_window_gr <- GenomicRanges::GRanges(
  seqnames = lncrna_coordinates$seqnames,
  ranges = IRanges::IRanges(
    start = pmax(
      1,
      lncrna_coordinates$start - cis_window
    ),
    end = lncrna_coordinates$end + cis_window
  ),
  strand = lncrna_coordinates$strand
)

# Create genomic ranges for protein-coding genes
protein_coding_gr <- GenomicRanges::GRanges(
  seqnames = protein_coding_genes$seqnames,
  ranges = IRanges::IRanges(
    start = protein_coding_genes$start,
    end = protein_coding_genes$end
  ),
  strand = protein_coding_genes$strand
)


# 10. Identify local protein-coding genes --------------------------------------
# Find protein-coding genes overlapping the expanded lncRNA regions
cis_hits <- GenomicRanges::findOverlaps(
  query = lncrna_window_gr,
  subject = protein_coding_gr,
  ignore.strand = TRUE
)

# Convert genomic overlap results into a candidate-pair table
cis_candidates <- tibble::tibble(
  lncRNA_index = S4Vectors::queryHits(cis_hits),
  target_index = S4Vectors::subjectHits(cis_hits)
) |>
  dplyr::mutate(
    lncRNA_transcript = lncrna_coordinates$transcript_name[lncRNA_index],
    lncRNA_gene_id = lncrna_coordinates$gene_id[lncRNA_index],
    lncRNA_gene_name = lncrna_coordinates$gene_name[lncRNA_index],
    lncRNA_start = lncrna_coordinates$start[lncRNA_index],
    lncRNA_end = lncrna_coordinates$end[lncRNA_index],
    lncRNA_TSS = lncrna_coordinates$lncRNA_TSS[lncRNA_index],
    lncRNA_strand = lncrna_coordinates$strand[lncRNA_index],
    target_gene_id = protein_coding_genes$gene_id[target_index],
    target_gene_name = protein_coding_genes$gene_name[target_index],
    target_start = protein_coding_genes$start[target_index],
    target_end = protein_coding_genes$end[target_index],
    target_TSS = protein_coding_genes$target_TSS[target_index],
    target_strand = protein_coding_genes$strand[target_index]
  ) |>
  dplyr::filter(lncRNA_gene_id != target_gene_id)

# Calculate signed and absolute TSS distances
cis_candidates <- cis_candidates |>
  dplyr::mutate(
    signed_TSS_distance = target_TSS - lncRNA_TSS,
    TSS_distance = abs(signed_TSS_distance),
    strand_relationship = dplyr::if_else(
      lncRNA_strand == target_strand,
      "same_strand",
      "opposite_strand"
    ),
    genomic_overlap = (
      lncRNA_start <= target_end &
        lncRNA_end >= target_start
    ),
    relative_position = dplyr::case_when(
      genomic_overlap ~ "overlapping",
      lncRNA_strand == "+" & signed_TSS_distance > 0 ~ "downstream",
      lncRNA_strand == "+" & signed_TSS_distance < 0 ~ "upstream",
      lncRNA_strand == "-" & signed_TSS_distance > 0 ~ "upstream",
      lncRNA_strand == "-" & signed_TSS_distance < 0 ~ "downstream",
      TRUE ~ "same_TSS"
    )
  )

# Remove duplicated lncRNA-target pairs
cis_candidates <- cis_candidates |>
  dplyr::distinct(
    lncRNA_transcript,
    target_gene_id,
    .keep_all = TRUE
  )

# Add a readable cis relationship classification
cis_candidates <- cis_candidates |>
  dplyr::mutate(
    cis_relationship = dplyr::case_when(
      genomic_overlap & strand_relationship == "same_strand" ~
        "overlapping_same_strand",
      genomic_overlap & strand_relationship == "opposite_strand" ~
        "overlapping_opposite_strand",
      !genomic_overlap & strand_relationship == "same_strand" ~
        paste0(relative_position, "_same_strand"),
      !genomic_overlap & strand_relationship == "opposite_strand" ~
        paste0(relative_position, "_opposite_strand"),
      TRUE ~ "other"
    )
  )

# Sort candidate genes by their distance to the lncRNA TSS
cis_candidates <- cis_candidates |>
  dplyr::arrange(
    lncRNA_transcript,
    TSS_distance
  )

# Inspect the number of candidate lncRNA-target relationships
cat(
  "Number of local lncRNA-target pairs:",
  nrow(cis_candidates),
  "\n"
)

# Inspect the number of unique candidate protein-coding genes
cat(
  "Number of unique local protein-coding genes:",
  dplyr::n_distinct(cis_candidates$target_gene_id),
  "\n"
)

# Inspect the distribution of genomic relationships
print(
  cis_candidates |>
    dplyr::count(cis_relationship, sort = TRUE)
)

# Save the local candidate table
readr::write_csv(
  cis_candidates,
  file.path(output_path, "cis_candidate_pairs.csv")
)


# 11. Prepare transcript abundance ---------------------------------------------
# Identify the transcript identifier column in the abundance matrix
tx_abundance_clean <- tx_abundance |>
  dplyr::rename(transcript_name = 1)

# Identify all prioritized lncRNA transcript names
lncrna_names <- unique(lncrna_coordinates$transcript_name)

# Identify protein-coding genes present in the local candidate table
candidate_target_gene_ids <- unique(cis_candidates$target_gene_id)

# Map local protein-coding genes to their transcript names
target_transcript_map <- tx2gene |>
  dplyr::filter(
    gene_id %in% candidate_target_gene_ids,
    transcript_type == "protein_coding"
  ) |>
  dplyr::select(
    transcript_name,
    transcript_id,
    gene_id,
    gene_name
  ) |>
  dplyr::distinct()

# Identify all transcripts required for the abundance analysis
transcripts_to_keep <- unique(
  c(
    lncrna_names,
    target_transcript_map$transcript_name
  )
)

# Restrict the abundance matrix to the relevant transcripts
tx_abundance_subset <- tx_abundance_clean |>
  dplyr::filter(transcript_name %in% transcripts_to_keep)

# Convert the abundance matrix to long format
tx_abundance_long <- tx_abundance_subset |>
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "sample",
    values_to = "TPM"
  ) |>
  dplyr::mutate(
    TPM = as.numeric(TPM)
  )

# Extract lncRNA transcript abundance
lncrna_abundance_long <- tx_abundance_long |>
  dplyr::filter(transcript_name %in% lncrna_names) |>
  dplyr::transmute(
    lncRNA_transcript = transcript_name,
    sample,
    lncRNA_TPM = TPM,
    lncRNA_abundance = log2(TPM + 1)
  )

# Aggregate protein-coding transcript TPM values at gene level
target_abundance_long <- tx_abundance_long |>
  dplyr::inner_join(
    target_transcript_map,
    by = "transcript_name"
  ) |>
  dplyr::group_by(
    gene_id,
    gene_name,
    sample
  ) |>
  dplyr::summarise(
    target_TPM = sum(TPM, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    target_abundance = log2(target_TPM + 1)
  )

# Attach the RNA-seq sample metadata to the abundance tables
rna_metadata_clean <- rna_sample_metadata |>
  dplyr::transmute(
    sample = names,
    cell_line,
    cell_type,
    sex
  )

# Add metadata to lncRNA abundance
lncrna_abundance_long <- lncrna_abundance_long |>
  dplyr::left_join(
    rna_metadata_clean,
    by = "sample"
  )

# Add metadata to target-gene abundance
target_abundance_long <- target_abundance_long |>
  dplyr::left_join(
    rna_metadata_clean,
    by = "sample"
  )

# Save the abundance tables
readr::write_csv(
  lncrna_abundance_long,
  file.path(output_path, "lncRNA_abundance_long.csv")
)

# Save the target-gene abundance table
readr::write_csv(
  target_abundance_long,
  file.path(output_path, "target_gene_abundance_long.csv")
)


# 12. Define the partial rank correlation function -----------------------------
# Calculate a rank-based correlation after adjusting for covariates
partial_rank_correlation <- function(data, x, y) {
  
  # Remove observations with missing values
  data <- data |>
    dplyr::filter(
      is.finite(.data[[x]]),
      is.finite(.data[[y]]),
      !is.na(cell_type),
      !is.na(cell_line)
    ) |>
    dplyr::mutate(
      cell_type = droplevels(factor(cell_type)),
      cell_line = droplevels(factor(cell_line))
    )
  
  # Return missing results when there are insufficient observations
  if (
    nrow(data) < min_n_correlation ||
    nlevels(data$cell_type) < 2 ||
    nlevels(data$cell_line) < 2
  ) {
    return(
      tibble::tibble(
        n = nrow(data),
        rho = NA_real_,
        pvalue = NA_real_
      )
    )
  }
  
  # Rank-transform both variables
  data$x_rank <- rank(data[[x]], ties.method = "average")
  data$y_rank <- rank(data[[y]], ties.method = "average")
  
  # Adjust lncRNA ranks for differentiation stage and cell line
  model_x <- stats::lm(
    x_rank ~ cell_type + cell_line,
    data = data
  )
  
  # Adjust target ranks for differentiation stage and cell line
  model_y <- stats::lm(
    y_rank ~ cell_type + cell_line,
    data = data
  )
  
  # Extract residuals
  residual_x <- stats::residuals(model_x)
  residual_y <- stats::residuals(model_y)
  
  # Return missing results if either residual vector has no variation
  if (
    !is.finite(stats::sd(residual_x)) ||
    !is.finite(stats::sd(residual_y)) ||
    stats::sd(residual_x) == 0 ||
    stats::sd(residual_y) == 0
  ) {
    return(
      tibble::tibble(
        n = nrow(data),
        rho = NA_real_,
        pvalue = NA_real_
      )
    )
  }
  
  # Calculate the partial rank correlation coefficient
  rho <- stats::cor(
    residual_x,
    residual_y,
    method = "pearson"
  )
  
  # Test the association while adjusting for the same covariates
  model_association <- stats::lm(
    y_rank ~ x_rank + cell_type + cell_line,
    data = data
  )
  
  # Extract the p-value for the lncRNA association
  pvalue <- summary(model_association)$coefficients[
    "x_rank",
    "Pr(>|t|)"
  ]
  
  # Return the correlation results
  tibble::tibble(
    n = nrow(data),
    rho = unname(rho),
    pvalue = unname(pvalue)
  )
}


# 13. Calculate lncRNA-target abundance associations ---------------------------
# Combine local candidate pairs with lncRNA abundance
lncrna_target_pairs <- cis_candidates |>
  dplyr::select(
    lncRNA_transcript,
    lncRNA_gene_id,
    lncRNA_gene_name,
    target_gene_id,
    target_gene_name,
    TSS_distance,
    cis_relationship
  ) |>
  dplyr::inner_join(
    lncrna_abundance_long,
    by = "lncRNA_transcript",
    relationship = "many-to-many"
  )

# Check the number of candidate lncRNA-target pairs
cis_candidates |>
  dplyr::distinct(lncRNA_transcript, target_gene_id) |>
  nrow()

# Check the number of samples per lncRNA transcript
lncrna_abundance_long |>
  dplyr::count(lncRNA_transcript) |>
  dplyr::count(n)

# Check whether each lncRNA-target pair has the expected number of samples
lncrna_target_pairs |>
  dplyr::distinct(lncRNA_transcript, target_gene_id, sample) |>
  dplyr::count(lncRNA_transcript, target_gene_id) |>
  dplyr::count(n)

# Add target-gene abundance for the same samples
lncrna_target_pairs <- lncrna_target_pairs |>
  dplyr::inner_join(
    target_abundance_long,
    by = c(
      "target_gene_id" = "gene_id",
      "target_gene_name" = "gene_name",
      "sample",
      "cell_line",
      "cell_type",
      "sex"
    )
  )

# Calculate adjusted correlations for each lncRNA-target pair
lncrna_target_correlations <- lncrna_target_pairs |>
  dplyr::group_by(
    lncRNA_transcript,
    lncRNA_gene_name,
    target_gene_id,
    target_gene_name,
    TSS_distance,
    cis_relationship
  ) |>
  dplyr::group_modify(
    ~ partial_rank_correlation(
      .x,
      x = "lncRNA_abundance",
      y = "target_abundance"
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    FDR = stats::p.adjust(pvalue, method = "BH")
  ) |>
  dplyr::arrange(FDR, dplyr::desc(abs(rho)))

# Save the abundance correlation results
readr::write_csv(
  lncrna_target_correlations,
  file.path(output_path, "lncRNA_target_abundance_correlations.csv")
)


# 14. Prepare significant differential splicing events -------------------------
# Extract the Ensembl gene identifier from each SUPPA2 event identifier
DSE_all <- DSE_all |>
  dplyr::mutate(
    event_gene_id = sub(";.*$", "", event_id)
  )

# Retain significant differential splicing events
DSE_significant <- DSE_all |>
  dplyr::filter(
    adj.P.Val < dse_fdr_cutoff,
    !is.na(adj.P.Val)
  ) |>
  dplyr::distinct(
    event_type,
    event_id,
    event_gene_id,
    gene_name,
    gene_type,
    contrast,
    .keep_all = TRUE
  )

# Identify lncRNA and target genes represented in the local candidate table
genes_of_interest <- unique(
  c(
    cis_candidates$lncRNA_gene_id,
    cis_candidates$target_gene_id
  )
)

# Restrict significant events to the genes of interest
DSE_local <- DSE_significant |>
  dplyr::filter(event_gene_id %in% genes_of_interest)

# Inspect the number of significant local events
cat(
  "Significant local DSE events:",
  nrow(DSE_local),
  "\n"
)

# Inspect the event distribution by gene type
print(
  DSE_local |>
    dplyr::count(gene_type, event_type, sort = TRUE)
)


# 15. Extract PSI values for significant local events --------------------------
# Initialize a list for the filtered PSI matrices
psi_local_list <- list()

# Iterate over all SUPPA2 event types
for (event_type in names(psi_list)) {
  
  # Identify significant events for the current event type
  selected_events <- DSE_local |>
    dplyr::filter(event_type == !!event_type) |>
    dplyr::pull(event_id) |>
    unique()
  
  # Extract the corresponding event identifiers from the PSI matrix
  available_events <- intersect(
    rownames(psi_list[[event_type]]),
    selected_events
  )
  
  # Subset the PSI matrix to the selected events
  psi_local_list[[event_type]] <- psi_list[[event_type]][
    available_events,
    ,
    drop = FALSE
  ]
  
}

# Convert the filtered PSI matrices to a single long table
psi_local_long <- purrr::imap_dfr(
  psi_local_list,
  function(psi_matrix, event_type) {
    
    # Convert the matrix to a dataframe
    psi_df <- as.data.frame(psi_matrix)
    
    # Preserve the event identifiers
    psi_df$event_id <- rownames(psi_matrix)
    
    # Convert PSI values to long format
    psi_df |>
      tidyr::pivot_longer(
        cols = -event_id,
        names_to = "sample",
        values_to = "PSI"
      ) |>
      dplyr::mutate(
        event_type = event_type,
        PSI = as.numeric(PSI),
        PSI = dplyr::na_if(PSI, NaN)
      )
    
  }
)

# Add gene identifiers and gene annotations to the PSI table
psi_local_long <- psi_local_long |>
  dplyr::mutate(
    event_gene_id = sub(";.*$", "", event_id)
  ) |>
  dplyr::left_join(
    DSE_local |>
      dplyr::select(
        event_id,
        event_gene_id,
        gene_name,
        gene_type
      ) |>
      dplyr::distinct(),
    by = c("event_id", "event_gene_id")
  ) |>
  dplyr::left_join(
    rna_metadata_clean,
    by = "sample"
  )

# Save the filtered PSI table
readr::write_csv(
  psi_local_long,
  file.path(output_path, "significant_local_PSI_long.csv")
)


# 16. Prepare proteomics abundance data ----------------------------------------
# Define a function to convert a proteomics matrix to long format
prepare_proteomics_long <- function(
    abundance_matrix,
    dataset_id,
    metadata
) {
  
  # Select metadata belonging only to the specified dataset
  selected_metadata <- metadata |>
    dplyr::filter(
      Dataset == dataset_id
    ) |>
    dplyr::select(
      Dataset,
      Sample_ID,
      Group,
      Day,
      Replicate
    )
  
  # Match metadata records to the abundance matrix column order
  selected_metadata <- selected_metadata[
    match(
      colnames(abundance_matrix)[-1],
      selected_metadata$Sample_ID
    ),
    ,
    drop = FALSE
  ]
  
  # Check that all abundance matrix samples have matching metadata
  if (
    anyNA(selected_metadata$Sample_ID) ||
    !identical(
      as.character(selected_metadata$Sample_ID),
      colnames(abundance_matrix)[-1]
    )
  ) {
    stop(
      paste0(
        "Sample metadata could not be matched correctly for ",
        dataset_id,
        ". Check Dataset and Sample_ID."
      )
    )
  }
  
  # Convert developmental day to numeric
  selected_metadata <- selected_metadata |>
    dplyr::mutate(
      Day = as.numeric(as.character(Day))
    )
  
  # Convert the abundance matrix to long format
  abundance_long <- abundance_matrix |>
    dplyr::select(
      Gene,
      dplyr::all_of(selected_metadata$Sample_ID)
    ) |>
    tidyr::pivot_longer(
      cols = -Gene,
      names_to = "Sample_ID",
      values_to = "protein_abundance"
    ) |>
    dplyr::mutate(
      protein_abundance = as.numeric(protein_abundance)
    ) |>
    dplyr::left_join(
      selected_metadata,
      by = "Sample_ID"
    ) |>
    dplyr::mutate(
      Dataset = dataset_id
    )
  
  # Return the long-format abundance table
  abundance_long
}

# Prepare MSV000087961 abundance data
msv87961_long <- prepare_proteomics_long(
  abundance_matrix = msv87961,
  dataset_id = "MSV000087961",
  metadata = proteomics_sample_metadata
)

# Prepare PXD056356/MSV000095985 abundance data
pxd056356_long <- prepare_proteomics_long(
  abundance_matrix = pxd056356,
  dataset_id = "PXD056356_MSV000095985",
  metadata = proteomics_sample_metadata
)

# Save the MSV000087961 abundance table
readr::write_csv(
  msv87961_long,
  file.path(output_path, "MSV000087961_proteomics_long.csv")
)

# Save the PXD056356 abundance table
readr::write_csv(
  pxd056356_long,
  file.path(output_path, "PXD056356_MSV000095985_proteomics_long.csv")
)


# 17. Summarize protein abundance by differentiation day -----------------------
# Calculate mean protein abundance for each gene and day in MSV000087961
msv87961_day_summary <- msv87961_long |>
  dplyr::group_by(Gene, Day) |>
  dplyr::summarise(
    mean_abundance = mean(protein_abundance, na.rm = TRUE),
    sd_abundance = stats::sd(protein_abundance, na.rm = TRUE),
    n_samples = sum(is.finite(protein_abundance)),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    dataset = "MSV000087961"
  )

# Calculate mean protein abundance for each gene and day in PXD056356
pxd056356_day_summary <- pxd056356_long |>
  dplyr::group_by(Gene, Day) |>
  dplyr::summarise(
    mean_abundance = mean(protein_abundance, na.rm = TRUE),
    sd_abundance = stats::sd(protein_abundance, na.rm = TRUE),
    n_samples = sum(is.finite(protein_abundance)),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    dataset = "PXD056356_MSV000095985"
  )

# Combine the independent protein abundance summaries
proteomics_day_summary <- dplyr::bind_rows(
  msv87961_day_summary,
  pxd056356_day_summary
)

# Save the protein abundance summaries
readr::write_csv(
  proteomics_day_summary,
  file.path(output_path, "proteomics_day_summary.csv")
)


# 18. Integrate differential protein abundance ---------------------------------
# Add dataset identifiers to the MSV000087961 differential results
msv87961_results_clean <- msv87961_results |>
  dplyr::mutate(
    dataset = "MSV000087961"
  )

# Add dataset identifiers to the PXD056356 differential results
pxd056356_results_clean <- pxd056356_results |>
  dplyr::mutate(
    dataset = "PXD056356_MSV000095985"
  )

# Combine the differential protein abundance results
proteomics_DEG <- dplyr::bind_rows(
  msv87961_results_clean,
  pxd056356_results_clean
)

# Rename the gene identifier for integration
proteomics_DEG <- proteomics_DEG |>
  dplyr::rename(
    target_gene_name = gene_name
  )

# Integrate differential protein abundance with local cis candidates
cis_proteomics_evidence <- cis_candidates |>
  dplyr::left_join(
    proteomics_DEG,
    by = "target_gene_name"
  )

# Save the integrated cis-proteomics table
readr::write_csv(
  cis_proteomics_evidence,
  file.path(output_path, "cis_proteomics_evidence.csv")
)


# 19. Inspect results ----------------------------------------------------------
# Inspect the prioritized lncRNA transcripts
print(
  lncrna_candidates |>
    dplyr::select(transcript_name, gene_name, gene_id, direction)
)

# Inspect the number of local candidate genes per lncRNA
print(
  cis_candidates |>
    dplyr::count(lncRNA_transcript, sort = TRUE)
)

# Inspect the most proximal local candidate pairs
print(
  cis_candidates |>
    dplyr::select(
      lncRNA_transcript,
      target_gene_name,
      TSS_distance,
      cis_relationship
    ) |>
    utils::head(20)
)

# Inspect significant DSE events by gene type and event class
print(
  DSE_local |>
    dplyr::count(gene_type, event_type, sort = TRUE)
)

# Inspect the number of PSI observations per event
print(
  psi_local_long |>
    dplyr::group_by(event_type, gene_type, event_id) |>
    dplyr::summarise(
      n_valid_PSI = sum(is.finite(PSI)),
      .groups = "drop"
    ) |>
    dplyr::count(event_type, gene_type, n_valid_PSI)
)

# Inspect the top abundance associations
print(
  lncrna_target_correlations |>
    dplyr::arrange(FDR) |>
    utils::head(20)
)

# Inspect the protein evidence for local candidate genes
print(
  cis_proteomics_evidence |>
    dplyr::select(
      lncRNA_transcript,
      target_gene_name,
      dataset,
      log2FC_per_day,
      FDR
    ) |>
    utils::head(20)
)


# 20. Define analysis parameters -----------------------------------------------
# Set the random seed for reproducibility
set.seed(42)

# Define the minimum TPM required for a target gene to be considered expressed
min_tpm <- 1

# Define the minimum number of samples in which a gene must be expressed
min_samples_expr <- 18

# Define the number of matched background genes per cis neighbor
n_background <- 200

# Define the minimum distance for same-chromosome background genes
trans_min_dist <- 5e6

# Define the FDR threshold for supporting evidence
evidence_fdr <- 0.05

# Define the empirical p-value threshold
emp_p_cutoff <- 0.05

# Define the maximum distance for near-cis relationships
near_cis_distance <- 250e3

# Define the maximum distance for divergent relationships
divergent_distance <- 2e3

# Define the minimum number of samples with valid PSI values
min_valid_psi <- 54

# Define the minimum standard deviation required for PSI values
min_psi_sd <- 0.02

# Define the number of bootstrap iterations
n_boot <- 1000

# # Define the directory containing SUPPA2 IOE files
# ioe_dir <- "/home/allanca/neurodev_proj/suppa2/events"

# Define the pattern identifying small-RNA host genes
host_pattern <- "^MIR[0-9A-Z-]+HG$|^SNHG"


# 21. Prepare samples, covariates, and helper functions ------------------------
# Identify samples shared between metadata and transcript abundance matrices
samples <- intersect(
  rna_metadata_clean$sample,
  colnames(tx_abundance_clean)
)

# Prepare the metadata for downstream analyses
meta <- rna_metadata_clean |>
  dplyr::filter(sample %in% samples) |>
  dplyr::mutate(
    # Extract numerical differentiation days from cell-type labels
    day = readr::parse_number(as.character(cell_type)),
    
    # Convert experimental stages into factors
    cell_type = factor(cell_type),
    
    # Convert cell lines into factors
    cell_line = factor(cell_line)
  )

# Construct the design matrix controlling for differentiation stage and cell line
design <- stats::model.matrix(
  ~ cell_type + cell_line,
  data = meta
)

# Calculate the QR decomposition of the design matrix
qr_design <- qr(design)

# Calculate the residual degrees of freedom for partial correlations
df_res <- length(samples) - qr_design$rank - 1

# Define a function to rank-transform each feature and remove covariate effects
rank_resid <- function(m) {
  
  # Convert the input matrix into a standard matrix
  m <- as.matrix(m)
  
  # Rank-transform each feature independently
  r <- t(apply(m, 1, rank))
  
  # Remove differentiation-stage and cell-line effects
  res <- t(qr.resid(qr_design, t(r)))
  
  # Restore the original matrix dimensions and names
  dimnames(res) <- dimnames(m)
  
  # Return the residualized matrix
  res
}

# Define a function to correlate one residualized vector against multiple features
cor_scan <- function(x_res, G_res) {
  
  # Calculate Pearson correlations between residualized vectors
  r <- as.numeric(stats::cor(x_res, t(G_res)))
  
  # Calculate the corresponding t-statistics
  tval <- r * sqrt(df_res / (1 - r^2))
  
  # Return gene identifiers, correlation coefficients, and p-values
  tibble::tibble(
    gene_id = rownames(G_res),
    rho = r,
    pvalue = 2 * stats::pt(-abs(tval), df_res)
  )
}

# Define the minimum number of observations required for correlation analyses
# Note: min_n_correlation must be defined in an earlier section
pcor_vec <- function(x, y) {
  
  # Identify samples with finite values in both vectors
  ok <- is.finite(x) & is.finite(y)
  
  # Initialize the output with the number of valid observations
  out <- c(
    n = sum(ok),
    rho = NA_real_,
    p = NA_real_
  )
  
  # Return NA values when the minimum sample requirement is not met
  if (sum(ok) < min_n_correlation) {
    return(out)
  }
  
  # Subset metadata to samples with valid observations
  d <- droplevels(meta[ok, , drop = FALSE])
  
  # Ensure that both covariates have at least two levels
  if (nlevels(d$cell_type) < 2 || nlevels(d$cell_line) < 2) {
    return(out)
  }
  
  # Construct the covariate design matrix
  X <- stats::model.matrix(
    ~ cell_type + cell_line,
    data = d
  )
  
  # Rank-transform and residualize the first vector
  rx <- stats::lm.fit(X, rank(x[ok]))$residuals
  
  # Rank-transform and residualize the second vector
  ry <- stats::lm.fit(X, rank(y[ok]))$residuals
  
  # Return NA values if either residualized vector has zero variance
  if (stats::sd(rx) == 0 || stats::sd(ry) == 0) {
    return(out)
  }
  
  # Calculate the partial correlation coefficient
  r <- stats::cor(rx, ry)
  
  # Calculate the residual degrees of freedom
  dfk <- sum(ok) - qr(X)$rank - 1
  
  # Calculate the corresponding two-sided p-value
  out[c("rho", "p")] <- c(
    r,
    2 * stats::pt(
      -abs(r * sqrt(dfk / (1 - r^2))),
      dfk
    )
  )
  
  # Return the correlation results
  out
}

# Remove transcript or gene version suffixes
strip_version <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

# Replace missing logical values with FALSE
yes <- function(x) {
  dplyr::coalesce(x, FALSE)
}


# 22. Construct gene-level expression matrices ---------------------------------
# Prepare a unique transcript-to-gene annotation table
tx_gene_map <- tx2gene |>
  dplyr::select(
    transcript_name,
    gene_id,
    transcript_type
  ) |>
  dplyr::distinct(
    transcript_name,
    .keep_all = TRUE
  )

# Restrict transcript abundance data to the selected samples
# Join transcript-level expression with gene annotations
tx_abundance_s <- tx_abundance_clean |>
  dplyr::select(
    transcript_name,
    dplyr::all_of(samples)
  ) |>
  dplyr::inner_join(
    tx_gene_map,
    by = "transcript_name"
  )

# Retain protein-coding transcripts
# Sum transcript TPM values to obtain gene-level TPM
pc_gene_tpm <- tx_abundance_s |>
  dplyr::filter(
    transcript_type == "protein_coding"
  ) |>
  dplyr::group_by(
    gene_id
  ) |>
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(samples),
      ~ sum(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

# Convert the gene-level expression table into a matrix
pc_mat <- as.matrix(
  tibble::column_to_rownames(
    pc_gene_tpm,
    "gene_id"
  )
)

# Identify genes expressed above the TPM threshold in the required number of samples
expressed <- rowSums(
  pc_mat >= min_tpm
) >= min_samples_expr

# Apply log2 transformation to expressed genes
pc_log <- log2(
  pc_mat[expressed, , drop = FALSE] + 1
)

# Rank-transform expression and remove covariate effects
pc_res <- rank_resid(pc_log)

# Remove genes with negligible residual variance
pc_res <- pc_res[
  apply(pc_res, 1, stats::sd) > 1e-8,
  ,
  drop = FALSE
]

# Retain only genes present in the residualized matrix
pc_log <- pc_log[
  rownames(pc_res),
  ,
  drop = FALSE
]

# Report the number of expressed protein-coding genes
cat(
  "Expressed protein-coding genes:",
  nrow(pc_log),
  "\n"
)

# Extract gene identifiers, symbols, chromosomes, and transcription start sites
gene_pos <- protein_coding_genes |>
  dplyr::transmute(
    gene_id,
    gene_name,
    chr = as.character(seqnames),
    tss = target_TSS
  )

# Calculate mean expression and differentiation-associated trajectories
gene_feat <- tibble::tibble(
  gene_id = rownames(pc_log),
  
  # Calculate average log2-transformed expression
  mean_expr = rowMeans(pc_log),
  
  # Calculate Spearman correlation with differentiation day
  traj = apply(
    pc_log,
    1,
    function(v) {
      stats::cor(
        v,
        meta$day,
        method = "spearman"
      )
    }
  )
) |>
  dplyr::left_join(
    gene_pos,
    by = "gene_id"
  )

# Count the number of annotated isoforms per gene
iso_counts <- tx_abundance_s |>
  dplyr::count(
    gene_id,
    name = "n_isoforms_gene"
  )

# Prepare genomic annotations for prioritized lncRNA transcripts
lnc_tbl <- lncrna_coordinates |>
  dplyr::transmute(
    lncRNA_transcript = transcript_name,
    transcript_id,
    lncRNA_gene_id = gene_id,
    lncRNA_gene_name = gene_name,
    direction,
    chr = as.character(seqnames),
    lnc_tss = lncRNA_TSS
  ) |>
  dplyr::distinct(
    lncRNA_transcript,
    .keep_all = TRUE
  ) |>
  dplyr::left_join(
    iso_counts,
    by = c("lncRNA_gene_id" = "gene_id")
  )

# Extract abundance values for prioritized lncRNA isoforms
lnc_iso <- tx_abundance_s |>
  dplyr::filter(
    transcript_name %in% lnc_tbl$lncRNA_transcript
  ) |>
  dplyr::distinct(
    transcript_name,
    .keep_all = TRUE
  ) |>
  dplyr::select(
    transcript_name,
    dplyr::all_of(samples)
  ) |>
  tibble::column_to_rownames(
    "transcript_name"
  ) |>
  as.matrix()

# Aggregate abundance of all isoforms belonging to prioritized lncRNA genes
lnc_gene <- tx_abundance_s |>
  dplyr::filter(
    gene_id %in% lnc_tbl$lncRNA_gene_id
  ) |>
  dplyr::group_by(
    gene_id
  ) |>
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(samples),
      ~ sum(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  ) |>
  tibble::column_to_rownames(
    "gene_id"
  ) |>
  as.matrix()

# Retain cis pairs whose target genes passed the expression filter
# Ensure that the prioritized lncRNA isoforms are present in the abundance matrix
cis_pairs <- cis_candidates |>
  dplyr::filter(
    target_gene_id %in% rownames(pc_res),
    lncRNA_transcript %in% rownames(lnc_iso)
  ) |>
  dplyr::distinct(
    lncRNA_transcript,
    target_gene_id,
    .keep_all = TRUE
  )

# Extract unique prioritized lncRNA isoforms with at least one expressed cis target
tx_with_cis <- unique(
  cis_pairs$lncRNA_transcript
)

# Report prioritized isoforms without local protein-coding candidates
cat(
  "\nPrioritized isoforms with NO local protein-coding candidate:\n"
)

# Identify prioritized lncRNAs absent from the cis candidate table
print(
  lncrna_candidates |>
    dplyr::anti_join(
      cis_candidates |>
        dplyr::distinct(
          transcript_name = lncRNA_transcript
        ),
      by = "transcript_name"
    ) |>
    dplyr::select(
      transcript_name,
      gene_name,
      gene_id
    )
)

# Report the total number of candidate pairs and expressed target pairs
cat(
  "\nPairs: all =",
  nrow(cis_candidates),
  "| expressed target =",
  nrow(cis_pairs),
  "\n"
)

# Inspect the distribution of samples across differentiation stages and cell lines
cat(
  "\nStage x cell line design:\n"
)

# Print the stage-by-cell-line contingency table
print(
  table(
    meta$cell_type,
    meta$cell_line
  )
)

# Identify samples missing from the first PSI matrix
cat(
  "\nSamples missing from the PSI matrices:\n"
)

# Print missing sample identifiers
print(
  setdiff(
    samples,
    colnames(psi_list[[1]])
  )
)


# 23. Genome-wide partial correlation and matched background analysis ----------
# Define a function to scan correlations for one prioritized lncRNA isoform
scan_one <- function(tx) {
  
  # Retrieve genomic information for the prioritized lncRNA
  info <- lnc_tbl[
    lnc_tbl$lncRNA_transcript == tx,
  ]
  
  # Extract and residualize the prioritized lncRNA expression profile
  x_res <- rank_resid(
    matrix(
      log2(lnc_iso[tx, samples] + 1),
      nrow = 1
    )
  )[1, ]
  
  # Retrieve candidate cis target gene identifiers
  cis_ids <- cis_candidates$target_gene_id[
    cis_candidates$lncRNA_transcript == tx
  ]
  
  # Calculate genome-wide partial correlations
  cor_scan(
    x_res,
    pc_res
  ) |>
    
    # Add gene-level expression and genomic information
    dplyr::left_join(
      gene_feat,
      by = "gene_id"
    ) |>
    
    # Exclude the host gene from the target scan
    dplyr::filter(
      gene_id != info$lncRNA_gene_id
    ) |>
    
    # Annotate candidate genes according to genomic proximity
    dplyr::mutate(
      lncRNA_transcript = tx,
      
      # Calculate absolute TSS distance for genes on the same chromosome
      dist_tss = dplyr::if_else(
        chr == info$chr,
        abs(tss - info$lnc_tss),
        NA_real_
      ),
      
      # Classify genes as cis candidates, background, or buffer
      set = dplyr::case_when(
        gene_id %in% cis_ids ~ "cis",
        is.na(dist_tss) ~ "background",
        dist_tss > trans_min_dist ~ "background",
        TRUE ~ "buffer"
      )
    )
}

# Perform genome-wide correlation scans for all prioritized lncRNA isoforms
scan_all <- purrr::map_dfr(
  tx_with_cis,
  scan_one
)

# Define a function to match background genes to each cis target
match_null <- function(df) {
  
  # Extract candidate cis targets
  cis <- df[
    df$set == "cis",
  ]
  
  # Extract eligible background genes
  pool <- df[
    df$set == "background",
  ]
  
  # Calculate standard deviations of trajectory and expression in the background
  sd_t <- stats::sd(pool$traj)
  sd_e <- stats::sd(pool$mean_expr)
  
  # Match background genes independently for each cis target
  purrr::map_dfr(
    seq_len(nrow(cis)),
    function(i) {
      
      # Calculate standardized Euclidean distances in expression-trajectory space
      d <- sqrt(
        ((pool$traj - cis$traj[i]) / sd_t)^2 +
          ((pool$mean_expr - cis$mean_expr[i]) / sd_e)^2
      )
      
      # Select the closest matched background genes
      bg <- abs(
        pool$rho[
          order(d)[
            seq_len(
              min(n_background, nrow(pool))
            )
          ]
        ]
      )
      
      # Calculate the mean absolute background correlation and empirical p-value
      tibble::tibble(
        target_gene_id = cis$gene_id[i],
        bg_mean_abs_rho = mean(bg),
        emp_p = (
          1 + sum(bg >= abs(cis$rho[i]))
        ) / (length(bg) + 1)
      )
    }
  )
}

# Generate matched null distributions independently for each lncRNA isoform
null_tbl <- scan_all |>
  dplyr::group_by(
    lncRNA_transcript
  ) |>
  dplyr::group_modify(
    ~ match_null(.x)
  ) |>
  dplyr::ungroup()

# Extract cis correlations and integrate matched-background statistics
coexpr <- scan_all |>
  dplyr::filter(
    set == "cis"
  ) |>
  dplyr::transmute(
    lncRNA_transcript,
    target_gene_id = gene_id,
    rho,
    pvalue,
    dist_tss,
    target_traj = traj
  ) |>
  dplyr::left_join(
    null_tbl,
    by = c(
      "lncRNA_transcript",
      "target_gene_id"
    )
  ) |>
  
  # Apply Benjamini-Hochberg correction across cis associations
  dplyr::mutate(
    FDR = stats::p.adjust(
      pvalue,
      method = "BH"
    )
  )

# Define genomic distance intervals for candidate cis pairs
decay_tbl <- coexpr |>
  dplyr::mutate(
    dist_bin = cut(
      dist_tss,
      c(0, 1e4, 5e4, 1e5, 2.5e5, 5e5, Inf),
      include.lowest = TRUE
    )
  ) |>
  
  # Summarize observed and matched-background correlation strengths
  dplyr::group_by(
    dist_bin
  ) |>
  dplyr::summarise(
    n_pairs = dplyr::n(),
    mean_abs_rho = mean(abs(rho)),
    mean_abs_rho_bg = mean(bg_mean_abs_rho),
    .groups = "drop"
  )

# Print the distance-decay summary
print(decay_tbl)

# Calculate the fraction of positive background correlations for each lncRNA
print(
  scan_all |>
    dplyr::filter(
      set == "background"
    ) |>
    dplyr::group_by(
      lncRNA_transcript
    ) |>
    dplyr::summarise(
      frac_positive_bg = mean(rho > 0),
      .groups = "drop"
    )
)


# 24. Evaluate isoform-specific associations -----------------------------------
# Define a function to compare absolute correlations between two features
boot_delta <- function(a, b, y, strata) {
  
  # Split sample indices according to differentiation stage
  idx <- split(
    seq_along(y),
    strata
  )
  
  # Perform stratified bootstrap resampling
  d <- replicate(
    n_boot,
    {
      
      # Resample observations independently within each stratum
      ii <- unlist(
        lapply(
          idx,
          function(i) {
            i[
              sample.int(
                length(i),
                replace = TRUE
              )
            ]
          }
        ),
        use.names = FALSE
      )
      
      # Calculate the difference in absolute correlations
      abs(stats::cor(a[ii], y[ii])) -
        abs(stats::cor(b[ii], y[ii]))
    }
  )
  
  # Return the 95% bootstrap confidence interval
  stats::quantile(
    d,
    c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
}

# Evaluate isoform specificity for each prioritized lncRNA
iso_spec <- purrr::map_dfr(
  tx_with_cis,
  function(tx) {
    
    # Retrieve genomic information for the prioritized lncRNA
    info <- lnc_tbl[
      lnc_tbl$lncRNA_transcript == tx,
    ]
    
    # Extract the abundance of the prioritized isoform
    iso <- lnc_iso[tx, samples]
    
    # Extract total gene-level abundance
    tot <- lnc_gene[info$lncRNA_gene_id, samples]
    
    # Calculate the abundance of all remaining isoforms
    oth <- pmax(
      tot - iso,
      0
    )
    
    # Calculate the relative abundance of the prioritized isoform
    frac <- ifelse(
      tot > 0,
      iso / tot,
      0
    )
    
    # Construct and residualize the four expression features
    feats <- rank_resid(
      rbind(
        iso = log2(iso + 1),
        gene = log2(tot + 1),
        other = log2(oth + 1),
        frac = frac
      )
    )
    
    # Evaluate each expressed cis target independently
    purrr::map_dfr(
      cis_pairs$target_gene_id[
        cis_pairs$lncRNA_transcript == tx
      ],
      function(g) {
        
        # Extract residualized target-gene expression
        y <- pc_res[g, ]
        
        # Calculate correlations between all lncRNA features and the target
        r <- suppressWarnings(
          stats::cor(
            t(feats),
            y
          )[, 1]
        )
        
        # Bootstrap the difference between isoform and total gene correlations
        ci_gene <- suppressWarnings(
          boot_delta(
            feats["iso", ],
            feats["gene", ],
            y,
            meta$cell_type
          )
        )
        
        # Bootstrap the difference between isoform and other-isoform correlations
        ci_other <- suppressWarnings(
          boot_delta(
            feats["iso", ],
            feats["other", ],
            y,
            meta$cell_type
          )
        )
        
        # Assemble isoform-specificity statistics
        tibble::tibble(
          lncRNA_transcript = tx,
          target_gene_id = g,
          rho_iso = r[["iso"]],
          rho_gene = r[["gene"]],
          rho_other = r[["other"]],
          rho_frac = r[["frac"]],
          d_gene = abs(r[["iso"]]) - abs(r[["gene"]]),
          d_gene_lo = ci_gene[1],
          d_gene_hi = ci_gene[2],
          d_other = abs(r[["iso"]]) - abs(r[["other"]]),
          d_other_lo = ci_other[1],
          d_other_hi = ci_other[2]
        )
      }
    )
  }
)


# 25. Link SUPPA2 splicing events to prioritized lncRNA isoforms ---------------
# Prepare prioritized lncRNA transcript identifiers
prio <- lnc_tbl |>
  dplyr::transmute(
    lncRNA_transcript,
    lncRNA_gene_id,
    event_gene_key = strip_version(lncRNA_gene_id),
    tx_key = strip_version(transcript_id)
  ) |>
  dplyr::distinct()

# Retain event-to-transcript mappings for events detected in the local DSE results
event2tx_local <- event2tx |>
  dplyr::transmute(
    event_id,
    event_gene_key = strip_version(gene_id),
    tx_key = strip_version(transcript_id)
  ) |>
  dplyr::filter(
    event_id %in% DSE_local$event_id
  ) |>
  dplyr::distinct(
    event_id,
    event_gene_key,
    tx_key
  )

# Map each event only to the prioritized transcript explicitly listed in event2tx
event_isoform_map <- event2tx_local |>
  dplyr::inner_join(
    prio,
    by = c(
      "event_gene_key",
      "tx_key"
    ),
    relationship = "many-to-many"
  ) |>
  dplyr::distinct(
    event_id,
    lncRNA_transcript,
    lncRNA_gene_id,
    tx_key
  )

# Identify the available differential splicing effect column
dpsi_candidates <- intersect(
  c("dPSI", "deltaPSI", "dpsi", "logFC"),
  names(DSE_local)
)

# Stop if no suitable effect column is available
if (!length(dpsi_candidates)) {
  stop(
    "No differential splicing effect column was found in DSE_local. ",
    "Please inspect names(DSE_local)."
  )
}

# Select the available effect column
dpsi_col <- dpsi_candidates[[1]]

# Extract local differential splicing results
event_effect <- DSE_local |>
  dplyr::select(
    event_id,
    event_type,
    contrast,
    adj.P.Val,
    effect = dplyr::all_of(dpsi_col)
  ) |>
  dplyr::inner_join(
    event_isoform_map,
    by = "event_id",
    relationship = "many-to-many"
  )

# Inspect the number of events mapped to each prioritized transcript
print(
  event_isoform_map |>
    dplyr::count(
      lncRNA_transcript,
      lncRNA_gene_id,
      name = "n_mapped_events"
    ) |>
    dplyr::arrange(
      lncRNA_gene_id,
      lncRNA_transcript
    )
)

# Inspect events mapped to more than one prioritized transcript
print(
  event_isoform_map |>
    dplyr::count(
      event_id,
      name = "n_prioritized_transcripts"
    ) |>
    dplyr::filter(
      n_prioritized_transcripts > 1
    ) |>
    dplyr::arrange(
      dplyr::desc(n_prioritized_transcripts)
    )
)

# Inspect the final event-to-transcript mapping
print(
  event_effect |>
    dplyr::select(
      event_id,
      event_type,
      contrast,
      lncRNA_transcript,
      lncRNA_gene_id,
      effect
    ) |>
    dplyr::arrange(
      lncRNA_gene_id,
      lncRNA_transcript,
      event_id,
      contrast
    )
)


# 26. Associate splicing events with neighboring gene expression ---------------
# Retain one PSI value per event and sample
psi_mat <- psi_local_long |>
  dplyr::distinct(
    event_id,
    sample,
    PSI
  ) |>
  tidyr::pivot_wider(
    names_from = sample,
    values_from = PSI
  ) |>
  tibble::column_to_rownames(
    "event_id"
  ) |>
  as.matrix()

# Restrict the PSI matrix to the selected RNA-seq samples
psi_mat <- psi_mat[
  ,
  samples,
  drop = FALSE
]

# Prepare event-level annotations
event_ann <- DSE_local |>
  dplyr::distinct(
    event_id,
    event_type,
    event_gene_id
  )

# Identify events with sufficient valid PSI observations and variability
valid_ev <- rownames(psi_mat)[
  rowSums(is.finite(psi_mat)) >= min_valid_psi &
    apply(
      psi_mat,
      1,
      stats::sd,
      na.rm = TRUE
    ) > min_psi_sd
]

# Retain annotations for informative events
ev <- event_ann |>
  dplyr::filter(
    event_id %in% valid_ev
  ) |>
  dplyr::mutate(
    event_gene_key = strip_version(event_gene_id)
  )

# Group informative target-gene events by their host genes
events_by_gene <- split(
  ev$event_id,
  ev$event_gene_key
)

# Retain all informative events mapped to prioritized lncRNA transcripts
lnc_event_map <- event_isoform_map |>
  dplyr::filter(
    event_id %in% valid_ev
  ) |>
  dplyr::distinct(
    lncRNA_transcript,
    lncRNA_gene_id,
    event_id
  )

# Group lncRNA events by the exact prioritized transcript
lnc_events_by_transcript <- split(
  lnc_event_map$event_id,
  lnc_event_map$lncRNA_transcript
)

# Define a function to calculate partial correlations between two features
mk <- function(test, e1, e2, x, y) {
  
  # Calculate the partial correlation while accounting for covariates
  r <- pcor_vec(
    x,
    y
  )
  
  # Return the association statistics
  tibble::tibble(
    test = test,
    event_id = e1,
    event_id2 = e2,
    n = r[["n"]],
    rho = r[["rho"]],
    p = r[["p"]]
  )
}

# Extract unique prioritized-transcript and target-gene combinations
pair_tbl <- cis_pairs |>
  dplyr::distinct(
    lncRNA_transcript,
    lncRNA_gene_id,
    target_gene_id
  )

# Evaluate informative splicing associations for each transcript-target pair
as_assoc <- purrr::pmap_dfr(
  pair_tbl,
  function(lncRNA_transcript, lncRNA_gene_id, target_gene_id) {
    
    # Retrieve events belonging specifically to this prioritized lncRNA transcript
    lnc_ev <- lnc_events_by_transcript[[
      lncRNA_transcript
    ]]
    
    # Retrieve informative events belonging to the target gene
    tgt_ev <- events_by_gene[[
      strip_version(target_gene_id)
    ]]
    
    # Extract total lncRNA gene expression
    lnc_x <- log2(
      lnc_gene[lncRNA_gene_id, samples] + 1
    )
    
    # Extract target-gene expression
    tgt_y <- pc_log[target_gene_id, samples]
    
    # Initialize a list to store association results
    out <- list()
    
    # Test this prioritized lncRNA transcript's splicing events against target-gene expression
    for (e in lnc_ev) {
      out[[length(out) + 1]] <-
        mk(
          "lncRNA_event_vs_target_expression",
          e,
          NA_character_,
          psi_mat[e, ],
          tgt_y
        )
    }
    
    # Test target-gene splicing events against lncRNA expression
    for (e in tgt_ev) {
      out[[length(out) + 1]] <-
        mk(
          "target_event_vs_lncRNA_expression",
          e,
          NA_character_,
          psi_mat[e, ],
          lnc_x
        )
    }
    
    # Test all possible event combinations for this transcript-target pair
    for (e1 in lnc_ev) {
      for (e2 in tgt_ev) {
        out[[length(out) + 1]] <-
          mk(
            "lncRNA_event_vs_target_event",
            e1,
            e2,
            psi_mat[e1, ],
            psi_mat[e2, ]
          )
      }
    }
    
    # Return NULL when no informative associations are available
    if (!length(out)) {
      return(NULL)
    }
    
    # Combine association results and append transcript and gene identifiers
    dplyr::bind_rows(out) |>
      dplyr::mutate(
        lncRNA_transcript = lncRNA_transcript,
        lncRNA_gene_id = lncRNA_gene_id,
        target_gene_id = target_gene_id
      )
  }
) |>
  
  # Correct p-values independently for each association category
  dplyr::group_by(
    test
  ) |>
  dplyr::mutate(
    FDR = stats::p.adjust(
      p,
      method = "BH"
    )
  ) |>
  dplyr::ungroup() |>
  
  # Add annotations for the first event
  dplyr::left_join(
    event_ann |>
      dplyr::select(
        event_id,
        event_type
      ),
    by = "event_id"
  ) |>
  
  # Add annotations for the second event
  dplyr::left_join(
    event_ann |>
      dplyr::transmute(
        event_id2 = event_id,
        event_type2 = event_type
      ),
    by = "event_id2"
  )

# Count the total and significant associations for each transcript-target pair
as_n <- as_assoc |>
  dplyr::group_by(
    lncRNA_transcript,
    lncRNA_gene_id,
    target_gene_id
  ) |>
  dplyr::summarise(
    n_as_tests = dplyr::n(),
    n_as_sig = sum(
      FDR < evidence_fdr,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Select the association with the smallest nominal p-value for each transcript-target pair
as_best <- as_assoc |>
  dplyr::filter(
    !is.na(p)
  ) |>
  dplyr::group_by(
    lncRNA_transcript,
    lncRNA_gene_id,
    target_gene_id
  ) |>
  dplyr::arrange(
    p,
    .by_group = TRUE
  ) |>
  dplyr::slice_head(
    n = 1
  ) |>
  dplyr::ungroup() |>
  
  # Retain the strongest association statistics
  dplyr::select(
    lncRNA_transcript,
    lncRNA_gene_id,
    target_gene_id,
    best_as_test = test,
    best_as_event = event_id,
    best_as_event2 = event_id2,
    best_as_type = event_type,
    best_as_type2 = event_type2,
    best_as_rho = rho,
    best_as_FDR = FDR
  )


# Validate that every event assigned to a prioritized transcript exists in event2tx
validation_event_map <- lnc_event_map |>
  dplyr::mutate(
    tx_key = strip_version(
      lnc_tbl$transcript_id[
        match(
          lnc_event_map$lncRNA_transcript,
          lnc_tbl$lncRNA_transcript
        )
      ]
    )
  ) |>
  dplyr::left_join(
    event2tx_local |>
      dplyr::distinct(
        event_id,
        tx_key
      ) |>
      dplyr::mutate(
        event2tx_match = TRUE
      ),
    by = c(
      "event_id",
      "tx_key"
    )
  )

# Count event-to-transcript assignments without a matching event2tx record
print(
  validation_event_map |>
    dplyr::summarise(
      n_assignments = dplyr::n(),
      n_unmatched = sum(
        is.na(event2tx_match)
      )
    )
)

# Inspect the number of events assigned to each prioritized transcript
print(
  lnc_event_map |>
    dplyr::count(
      lncRNA_transcript,
      lncRNA_gene_id,
      name = "n_events"
    ) |>
    dplyr::arrange(
      lncRNA_gene_id,
      lncRNA_transcript
    )
)

# Confirm that association results retain transcript-level identifiers
print(
  as_assoc |>
    dplyr::count(
      lncRNA_transcript,
      target_gene_id,
      test
    ) |>
    dplyr::arrange(
      lncRNA_transcript,
      target_gene_id,
      test
    )
)


# 27. Harmonize RNA and protein expression trajectories -------------------------
# Construct a design matrix controlling for cell line
X_day <- stats::model.matrix(
  ~ day + cell_line,
  data = meta
)

# Define a function to estimate differentiation-associated expression slopes
slope_of <- function(m) {
  
  # Fit the linear model and extract the differentiation-day coefficient
  stats::lm.fit(
    X_day,
    t(m)
  )$coefficients["day", ]
}

# Calculate differentiation-associated slopes for protein-coding target genes
target_slope <- tibble::tibble(
  target_gene_id = rownames(pc_log),
  target_slope = slope_of(pc_log)
)

# Calculate differentiation-associated slopes for prioritized lncRNA isoforms
lnc_slope <- tibble::tibble(
  lncRNA_transcript = rownames(lnc_iso),
  lnc_slope = slope_of(
    log2(lnc_iso + 1)
  )
)

# Harmonize the two proteomics datasets
# Retain the most significant protein-level result for each gene and dataset
prot_wide <- proteomics_DEG |>
  dplyr::mutate(
    ds = dplyr::if_else(
      dataset == "MSV000087961",
      "A",
      "B"
    )
  ) |>
  
  # Select gene symbols, protein slopes, and FDR values
  dplyr::select(
    target_gene_name,
    ds,
    prot_slope = log2FC_per_day,
    prot_FDR = FDR
  ) |>
  
  # Identify the strongest protein-level result per gene and dataset
  dplyr::group_by(
    target_gene_name,
    ds
  ) |>
  dplyr::slice_min(
    prot_FDR,
    n = 1,
    with_ties = FALSE
  ) |>
  dplyr::ungroup() |>
  
  # Convert the two datasets into separate columns
  tidyr::pivot_wider(
    names_from = ds,
    values_from = c(
      prot_slope,
      prot_FDR
    )
  )

# Count candidate target genes not found in the proteomics datasets by symbol
# CHECK: inspect gene-symbol aliases if this number is unexpectedly high
cat(
  "\nCandidate targets not found in proteomics by symbol:",
  length(
    setdiff(
      unique(cis_pairs$target_gene_name),
      prot_wide$target_gene_name
    )
  ),
  "\n"
)

# Calculate RNA expression slopes for all detected protein-coding genes
protein_baseline <- tibble::tibble(
  gene_id = rownames(pc_log),
  rna_slope = slope_of(pc_log)
) |>
  
  # Add gene symbols
  dplyr::left_join(
    gene_pos |>
      dplyr::select(
        gene_id,
        gene_name
      ),
    by = "gene_id"
  ) |>
  
  # Match detected genes to protein-level trajectories
  dplyr::inner_join(
    prot_wide,
    by = c(
      "gene_name" = "target_gene_name"
    )
  ) |>
  
  # Calculate the fraction of significant and RNA-concordant protein slopes
  dplyr::summarise(
    n_detected = dplyr::n(),
    
    # Dataset A: significant protein-level slopes
    A_sig = mean(
      prot_FDR_A < evidence_fdr,
      na.rm = TRUE
    ),
    
    # Dataset A: significant and RNA-concordant protein-level slopes
    A_sig_concordant = mean(
      prot_FDR_A < evidence_fdr &
        sign(prot_slope_A) == sign(rna_slope),
      na.rm = TRUE
    ),
    
    # Dataset B: significant protein-level slopes
    B_sig = mean(
      prot_FDR_B < evidence_fdr,
      na.rm = TRUE
    ),
    
    # Dataset B: significant and RNA-concordant protein-level slopes
    B_sig_concordant = mean(
      prot_FDR_B < evidence_fdr &
        sign(prot_slope_B) == sign(rna_slope),
      na.rm = TRUE
    )
  )

# Print the genome-wide protein-level baseline
print(protein_baseline)


# 28. Integrate all evidence into the master table ------------------------------
# Retain the primary genomic information for each lncRNA-target pair
master <- cis_pairs |>
  dplyr::select(
    lncRNA_transcript,
    lncRNA_gene_id,
    lncRNA_gene_name,
    target_gene_id,
    target_gene_name,
    TSS_distance,
    cis_relationship,
    strand_relationship,
    genomic_overlap
  ) |>
  
  # Add lncRNA transcript direction and gene isoform counts
  dplyr::left_join(
    lnc_tbl |>
      dplyr::select(
        lncRNA_transcript,
        direction,
        n_isoforms_gene
      ),
    by = "lncRNA_transcript"
  ) |>
  
  # Add WGCNA module assignments
  dplyr::left_join(
    module_transcripts |>
      dplyr::distinct(
        lncRNA_transcript = transcript_name,
        moduleColors
      ),
    by = "lncRNA_transcript"
  ) |>
  
  # Add genome-wide co-expression and matched-null statistics
  dplyr::left_join(
    coexpr |>
      dplyr::select(
        lncRNA_transcript,
        target_gene_id,
        rho,
        pvalue,
        FDR,
        emp_p,
        bg_mean_abs_rho
      ),
    by = c(
      "lncRNA_transcript",
      "target_gene_id"
    )
  ) |>
  
  # Add isoform-specificity statistics
  dplyr::left_join(
    iso_spec,
    by = c(
      "lncRNA_transcript",
      "target_gene_id"
    )
  ) |>
  
  # Add transcript-specific splicing evidence counts
  dplyr::left_join(
    as_n,
    by = c(
      "lncRNA_transcript",
      "lncRNA_gene_id",
      "target_gene_id"
    )
  ) |>
  
  # Add the strongest transcript-specific splicing association
  dplyr::left_join(
    as_best,
    by = c(
      "lncRNA_transcript",
      "lncRNA_gene_id",
      "target_gene_id"
    )
  ) |>
  
  # Add lncRNA expression trajectories
  dplyr::left_join(
    lnc_slope,
    by = "lncRNA_transcript"
  ) |>
  
  # Add target-gene expression trajectories
  dplyr::left_join(
    target_slope,
    by = "target_gene_id"
  ) |>
  
  # Add protein-level trajectories
  dplyr::left_join(
    prot_wide,
    by = "target_gene_name"
  )

# Annotate the biological relationship between each lncRNA and target gene
master <- master |>
  dplyr::mutate(
    
    # Classify overlapping and neighboring genomic arrangements
    pair_class = dplyr::case_when(
      genomic_overlap &
        strand_relationship == "opposite_strand" ~ "antisense_overlap",
      
      strand_relationship == "opposite_strand" &
        grepl("^upstream", cis_relationship) &
        TSS_distance <= divergent_distance ~ "divergent",
      
      genomic_overlap ~ "sense_overlap",
      
      TRUE ~ "neighbor"
    ),
    
    # Identify potential small-RNA host genes
    small_rna_host = grepl(
      host_pattern,
      lncRNA_gene_name
    ),
    
    # Evaluate whether lncRNA and target expression trajectories are concordant
    co_directional = sign(lnc_slope) == sign(target_slope),
    
    # Evaluate whether co-expression direction agrees with the product of RNA slopes
    rho_matches_trajectory = sign(rho) ==
      sign(lnc_slope * target_slope),
    
    # Identify significant and concordant protein trajectories in dataset A
    conc_A = yes(
      prot_FDR_A < evidence_fdr &
        sign(prot_slope_A) == sign(target_slope)
    ),
    
    # Identify significant and discordant protein trajectories in dataset A
    disc_A = yes(
      prot_FDR_A < evidence_fdr &
        sign(prot_slope_A) != sign(target_slope)
    ),
    
    # Identify significant and concordant protein trajectories in dataset B
    conc_B = yes(
      prot_FDR_B < evidence_fdr &
        sign(prot_slope_B) == sign(target_slope)
    ),
    
    # Identify significant and discordant protein trajectories in dataset B
    disc_B = yes(
      prot_FDR_B < evidence_fdr &
        sign(prot_slope_B) != sign(target_slope)
    ),
    
    # Classify whether the prioritized isoform is more strongly associated
    # with the target than total gene-level expression or other isoforms
    isoform_class = dplyr::case_when(
      is.na(d_gene_lo) ~ NA_character_,
      d_gene_lo > 0 ~ "isoform_specific",
      d_gene_hi < 0 ~ "gene_level_stronger",
      TRUE ~ "locus_level"
    ),
    
    # L1: genomic proximity and cis relationship
    L1_proximity =
      TSS_distance <= near_cis_distance |
      pair_class != "neighbor",
    
    # L2: significant co-expression exceeding the matched background
    L2_coexpression = yes(
      FDR < evidence_fdr &
        emp_p <= emp_p_cutoff
    ),
    
    # L3: evidence supporting isoform-specific association
    L3_isoform_specific = yes(
      isoform_class == "isoform_specific"
    ),
    
    # L4: evidence of associated splicing events
    L4_splicing = yes(
      dplyr::coalesce(n_as_sig, 0L) > 0
    ),
    
    # L5: reproducible protein-level concordance without detected discordance
    L5_protein =
      (conc_A | conc_B) &
      !(disc_A | disc_B),
    
    # Tier 1: proximity, co-expression, protein support, and additional
    # isoform-specificity or splicing evidence
    tier = dplyr::case_when(
      L1_proximity &
        L2_coexpression &
        L5_protein &
        (L3_isoform_specific | L4_splicing) ~ "Tier 1",
      
      # Tier 2: proximity and co-expression with at least one additional
      # isoform-specificity, splicing, or protein-level evidence
      L1_proximity &
        L2_coexpression &
        (L3_isoform_specific | L4_splicing | L5_protein) ~ "Tier 2",
      
      # Tier 3: proximity and co-expression without additional evidence
      L1_proximity &
        L2_coexpression ~ "Tier 3",
      
      # Unsupported: pairs not meeting the minimum evidence criteria
      TRUE ~ "Unsupported"
    )
  ) |>
  
  # Order candidate pairs according to evidence tier and FDR
  dplyr::arrange(
    tier,
    FDR
  )

# Count candidate pairs assigned to each evidence tier
print(
  master |>
    dplyr::count(
      tier
    )
)

# Inspect all candidate pairs supported by at least one evidence tier
print(
  master |>
    dplyr::filter(
      tier != "Unsupported"
    ) |>
    dplyr::select(
      lncRNA_transcript,
      target_gene_name,
      TSS_distance,
      pair_class,
      rho,
      FDR,
      emp_p,
      isoform_class,
      n_as_sig,
      conc_A,
      conc_B,
      small_rna_host,
      tier
    )
)


# 29. Export final results ------------------------------------------------------
# Export the master cis-regulatory evidence table
readr::write_csv(
  master,
  file.path(
    output_path,
    "cis_evidence_master.csv"
  )
)

# Export genome-wide cis co-expression statistics
readr::write_csv(
  coexpr,
  file.path(
    output_path,
    "coexpression_vs_matched_null.csv"
  )
)

# Export distance-dependent correlation summaries
readr::write_csv(
  decay_tbl,
  file.path(
    output_path,
    "distance_decay.csv"
  )
)

# Export isoform-specificity statistics
readr::write_csv(
  iso_spec,
  file.path(
    output_path,
    "isoform_specificity.csv"
  )
)

# Export splicing-neighbor association statistics
readr::write_csv(
  as_assoc,
  file.path(
    output_path,
    "splicing_neighbor_associations.csv"
  )
)

# Export SUPPA2 event effects oriented to prioritized isoforms
readr::write_csv(
  event_effect,
  file.path(
    output_path,
    "event_effect_prioritized_isoform.csv"
  )
)

# Export genome-wide protein-level concordance statistics
readr::write_csv(
  protein_baseline,
  file.path(
    output_path,
    "protein_baseline.csv"
  )
)

# Save the genome-wide correlation scan
saveRDS(
  scan_all,
  file.path(
    output_path,
    "genomewide_scan.rds"
  )
)

# Save the filtered PSI matrix
saveRDS(
  psi_mat,
  file.path(
    output_path,
    "psi_mat_local.rds"
  )
)


# 30. Plot expression of neighboring protein-coding genes ---------------------
# Define the minimum TPM threshold for gene expression
min_tpm_plot <- 1

# Define the minimum number of samples required for expression within each stage
min_samples_plot <- 9

# Define numeric differentiation stages
days_plot <- c(0, 4, 9, 37)

# Define corresponding labels for plotting
day_labels <- c(
  "0" = "D0",
  "4" = "D04",
  "9" = "D09",
  "37" = "D37"
)

# Identify expressed neighboring genes separately for each differentiation stage
neighbor_expression <- purrr::map_dfr(
  days_plot,
  function(day_i) {
    
    # Retrieve sample names belonging to the current differentiation stage
    stage_samples <- meta$sample[
      meta$day == day_i
    ]
    
    # Stop execution if no samples are available for the current stage
    if (length(stage_samples) == 0) {
      stop(
        paste("No samples found for differentiation stage:", day_i)
      )
    }
    
    # Check whether all selected samples are present in pc_mat
    if (!all(stage_samples %in% colnames(pc_mat))) {
      stop(
        paste(
          "Some samples from stage",
          day_i,
          "are missing from pc_mat."
        )
      )
    }
    
    # Check whether gene identifiers are available as row names
    if (is.null(rownames(pc_mat))) {
      stop(
        "pc_mat has no row names containing gene identifiers."
      )
    }
    
    # Count samples in which each gene reaches the expression threshold
    expressed_genes <- rowSums(
      pc_mat[
        ,
        stage_samples,
        drop = FALSE
      ] >= min_tpm_plot,
      na.rm = TRUE
    )
    
    # Construct the stage-specific expression table
    tibble::tibble(
      target_gene_id = rownames(pc_mat),
      n_expressed_samples = as.integer(expressed_genes),
      day = unname(day_labels[as.character(day_i)])
    ) |>
      
      # Retain genes expressed in at least the required number of samples
      dplyr::filter(
        n_expressed_samples >= min_samples_plot
      )
  }
)

# Associate neighboring genes with their stage-specific expression status
neighbor_counts <- neighbor_tbl |>
  dplyr::inner_join(
    neighbor_expression,
    by = "target_gene_id"
  ) |>
  
  # Count distinct expressed neighboring genes per lncRNA host gene and stage
  dplyr::group_by(
    lncRNA_gene_id,
    lncRNA_gene_name,
    day
  ) |>
  dplyr::summarise(
    n_expressed = dplyr::n_distinct(target_gene_id),
    .groups = "drop"
  )

# Generate all combinations of lncRNA host genes and differentiation stages
plot_df <- tidyr::expand_grid(
  neighbor_total,
  day = unname(day_labels)
) |>
  dplyr::left_join(
    neighbor_counts,
    by = c(
      "lncRNA_gene_id",
      "lncRNA_gene_name",
      "day"
    )
  ) |>
  dplyr::mutate(
    n_expressed = dplyr::coalesce(
      n_expressed,
      0L
    )
  )

# Add the total number of genomic neighboring genes as a fifth category
plot_df <- dplyr::bind_rows(
  plot_df,
  neighbor_total |>
    dplyr::mutate(
      day = "Total",
      n_expressed = n_total
    )
)

# Define the order of differentiation stages and total neighbors
plot_df <- plot_df |>
  dplyr::mutate(
    day = factor(
      day,
      levels = c(
        "D0",
        "D04",
        "D09",
        "D37",
        "Total"
      )
    )
  )

# Order lncRNA host genes by decreasing total number of neighboring genes
gene_order <- neighbor_total |>
  dplyr::arrange(
    dplyr::desc(n_total),
    lncRNA_gene_name
  ) |>
  dplyr::pull(
    lncRNA_gene_name
  )

# Apply the host gene ordering to the plotting data
plot_df <- plot_df |>
  dplyr::mutate(
    lncRNA_gene_name = factor(
      lncRNA_gene_name,
      levels = gene_order
    )
  )

# Define colors for differentiation stages and total neighboring genes
day_colors <- c(
  "D0" = "#B7D9D5",
  "D04" = "#80B7B3",
  "D09" = "#4E8589",
  "D37" = "#244C5A",
  "Total" = "#D17C35"
)

# Generate the grouped barplot
p_neighbor_expression <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x = lncRNA_gene_name,
    y = n_expressed,
    fill = day
  )
) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(
      width = 0.85
    ),
    width = 0.78,
    colour = "white",
    linewidth = 0.2
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = n_expressed
    ),
    position = ggplot2::position_dodge(
      width = 0.85
    ),
    vjust = -0.55,
    size = 2.5,
    fontface = "bold",
    colour = "#222222",
    show.legend = FALSE,
    check_overlap = TRUE
  ) +
  ggplot2::scale_fill_manual(
    values = day_colors,
    breaks = names(day_colors),
    name = NULL
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0.02, 0.18)
    )
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Neighboring protein-coding genes"
  ) +
  ggplot2::theme_classic(
    base_size = 10
  ) +
  ggplot2::theme(
    legend.position = "right",
    legend.text = ggplot2::element_text(
      size = 9,
      colour = "#222222"
    ),
    legend.key.size = grid::unit(
      3,
      "mm"
    ),
    axis.text.x = ggplot2::element_text(
      angle = 60,
      hjust = 1,
      vjust = 1,
      colour = "#222222",
      size = 8
    ),
    axis.text.y = ggplot2::element_text(
      colour = "#222222",
      size = 9
    ),
    axis.title.y = ggplot2::element_text(
      size = 10,
      colour = "#222222"
    ),
    plot.margin = ggplot2::margin(
      4,
      8,
      5,
      5
    )
  )

# Display the plot
print(p_neighbor_expression)

# Export the plot as a vector PDF
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/cis_act_expressed_neighbors.pdf",
  plot = p_neighbor_expression,
  width = 7.5,
  height = 3.5
)


# 31. Binary heatmap of evidence layers across lncRNA-target gene pairs ----------
# Define evidence layers
layer_cols <- c(
  "L1_proximity",
  "L2_coexpression",
  "L3_isoform_specific",
  "L4_splicing",
  "L5_protein"
)

# Define evidence layer labels
layer_labels <- c(
  "L1 Proximity",
  "L2 Co-expression",
  "L3 Isoform-specific",
  "L4 Splicing",
  "L5 Protein"
)

# Define WGCNA module colors
module_cols <- c(
  blue      = "#3C78A8",
  brown     = "#9A6B4F",
  turquoise = "#35A7A0",
  yellow    = "#D8B33E",
  green     = "#4C956C",
  red       = "#C65353",
  pink      = "#D477A8",
  purple    = "#8064A2",
  black     = "#444444",
  magenta   = "#B64F9B"
)

# Define lncRNA expression trend colors
trend_cols <- c(
  UP = "#D55E00",
  DOWN = "#0072B2"
)

# Define logical annotation colors
lgl_cols <- c(
  "TRUE" = "#4D4D4D",
  "FALSE" = "#E6E6E6"
)

# Define binary heatmap colors
cell_cols <- c(
  "1" = "#222222",
  "0" = "white"
)

# Prepare the heatmap annotation data
hm_df <- master |>
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(layer_cols),
      ~ dplyr::coalesce(as.logical(.x), FALSE)
    )
  ) |>
  dplyr::arrange(
    lncRNA_gene_name,
    target_gene_name
  )

# Check whether all expression trends have corresponding colors
stopifnot(
  all(hm_df$direction %in% names(trend_cols))
)

# Identify WGCNA modules without an assigned color
missing_mod <- setdiff(
  unique(stats::na.omit(hm_df$moduleColors)),
  names(module_cols)
)

# Warn if any WGCNA modules are missing from the color palette
if (length(missing_mod) > 0) {
  warning(
    "Modules without color: ",
    paste(missing_mod, collapse = ", ")
  )
}

# Extract unique lncRNA host gene names
gene_levels <- unique(
  hm_df$lncRNA_gene_name
)

# Generate distinct colors for lncRNA host genes
gene_cols <- stats::setNames(
  grDevices::hcl.colors(
    length(gene_levels),
    "Dynamic"
  ),
  gene_levels
)

# Retain colors corresponding to modules present in the dataset
module_cols_used <- module_cols[
  names(module_cols) %in% hm_df$moduleColors
]

# Generate unique column identifiers for lncRNA-target pairs
col_ids <- make.unique(
  paste(
    hm_df$lncRNA_transcript,
    hm_df$target_gene_name,
    sep = " | "
  )
)

# Construct the binary evidence matrix
mat <- t(
  as.matrix(
    hm_df[, layer_cols]
  )
)

# Assign evidence layer labels and unique pair identifiers
mat <- matrix(
  as.integer(mat),
  nrow = nrow(mat),
  dimnames = list(
    layer_labels,
    col_ids
  )
)

# Define a helper function for logical annotation factors
lgl_fct <- function(x) {
  factor(
    as.character(x),
    levels = c("TRUE", "FALSE")
  )
}

# Generate the top annotation containing lncRNA characteristics
top_ha <- ComplexHeatmap::columnAnnotation(
  `lncRNA gene` = hm_df$lncRNA_gene_name,
  `lncRNA module` = hm_df$moduleColors,
  `lncRNA trend` = hm_df$direction,
  `Co-directional` = lgl_fct(hm_df$co_directional),
  `Small RNA host` = lgl_fct(hm_df$small_rna_host),
  
  # Define annotation color mappings
  col = list(
    `lncRNA gene` = gene_cols,
    `lncRNA module` = module_cols_used,
    `lncRNA trend` = trend_cols,
    `Co-directional` = lgl_cols,
    `Small RNA host` = lgl_cols
  ),
  
  # Define the color used for missing annotation values
  na_col = "grey85",
  
  # Display legends for module, trend, and logical annotations
  show_legend = c(
    FALSE,
    TRUE,
    TRUE,
    TRUE,
    TRUE
  ),
  
  # Define annotation borders
  gp = grid::gpar(
    col = "white",
    lwd = 0.2
  ),
  
  # Define annotation bar dimensions
  simple_anno_size = grid::unit(
    3,
    "mm"
  ),
  
  # Define spacing between annotations
  gap = grid::unit(
    0.6,
    "mm"
  ),
  
  # Position annotation labels
  annotation_name_side = "left",
  
  # Define annotation label typography
  annotation_name_gp = grid::gpar(
    fontsize = 7,
    fontface = "bold"
  )
)

# Identify pairs supported by L2 co-expression evidence
l2_idx <- which(
  hm_df$L2_coexpression %in% TRUE
)

# Generate bottom annotations highlighting L2-supported pairs
bottom_ha <- ComplexHeatmap::columnAnnotation(
  labels = ComplexHeatmap::anno_mark(
    at = l2_idx,
    labels = col_ids[l2_idx],
    which = "column",
    side = "bottom",
    
    # Define pair label typography
    labels_gp = grid::gpar(
      fontsize = 6
    ),
    
    # Define annotation connector height
    link_height = grid::unit(
      3,
      "mm"
    ),
    
    # Define spacing around pair labels
    padding = grid::unit(
      0.5,
      "mm"
    )
  ),
  
  # Hide the bottom annotation title
  show_annotation_name = FALSE
)

# Generate the binary evidence heatmap
ht <- ComplexHeatmap::Heatmap(
  mat,
  
  # Define heatmap legend title and binary colors
  name = "Evidence",
  col = cell_cols,
  
  # Define borders between heatmap cells
  rect_gp = grid::gpar(
    col = "grey88",
    lwd = 0.3
  ),
  
  # Add top and bottom annotations
  top_annotation = top_ha,
  bottom_annotation = bottom_ha,
  
  # Group columns according to lncRNA host gene
  column_split = factor(
    hm_df$lncRNA_gene_name,
    levels = gene_levels
  ),
  
  # Cluster columns within each lncRNA host gene
  cluster_columns = TRUE,
  
  # Hide column dendrograms
  show_column_dend = FALSE,
  
  # Define column clustering distance
  clustering_distance_columns = "euclidean",
  
  # Define column clustering method
  clustering_method_columns = "ward.D2",
  
  # Define spacing between lncRNA gene groups
  column_gap = grid::unit(
    1,
    "mm"
  ),
  
  # Rotate lncRNA gene group labels
  column_title_rot = 90,
  
  # Define lncRNA gene group label typography
  column_title_gp = grid::gpar(
    fontsize = 6,
    fontface = "bold"
  ),
  
  # Hide individual column names
  show_column_names = FALSE,
  
  # Preserve the predefined evidence layer order
  cluster_rows = FALSE,
  
  # Display evidence layer labels
  show_row_names = TRUE,
  
  # Position evidence layer labels
  row_names_side = "left",
  
  # Define evidence layer label typography
  row_names_gp = grid::gpar(
    fontsize = 7
  ),
  
  # Remove row title
  row_title = NULL,
  
  # Define heatmap border
  border = "grey60",
  
  # Define heatmap height according to the number of evidence layers
  height = grid::unit(
    5 * nrow(mat),
    "mm"
  ),
  
  # Preserve vector rendering
  use_raster = FALSE,
  
  # Define binary evidence legend
  heatmap_legend_param = list(
    title = "Layer evidence",
    at = c("1", "0"),
    labels = c("Present", "Absent"),
    border = "grey60"
  )
)

# Open the PDF graphics device
grDevices::pdf(
  "/home/allanca/neurodev_proj/images/cis_act_htmap.pdf",
  width = 8,
  height = 4.5
)

# Draw the heatmap and merge legends
ComplexHeatmap::draw(
  ht,
  merge_legends = TRUE,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# Close the PDF graphics device
grDevices::dev.off()


# 32. Expression trajectories of co-expression pairs ---------------------------
# Read multiomic DEG-DAP results merged
DEG_DAP <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_protein_validation.csv")

# Adjusting study column
DEG_DAP <- DEG_DAP |>
  dplyr::mutate(
    study = dplyr::case_when(
      grepl("^GSE", accession) ~ "RNA",
      grepl("87961$", accession) ~ "prot_A",
      TRUE ~ "prot_B"
    )
  )

# Define the expression colors for each transcript type
expression_colors <- c(
  protein_coding = "#04F06A",
  lncRNA = "#41521F"
)

# Define the custom color for the proteomic bars
dap_bar_color <- "#6688A6"

# Define the order of studies in the proteomic barplots
study_levels <- c("RNA", "prot_A", "prot_B")

# Define the timepoint order and labels
day_levels <- c(0, 4, 9, 37)

# Define the display labels for the timepoints
day_labels <- c(
  "0" = "D0",
  "4" = "D04",
  "9" = "D09",
  "37" = "D37"
)

# Define the minimum number of samples required to calculate a confidence interval
min_samples_ci <- 2

# Define the height allocated to each pair in the final figure
pair_height_mm <- 38

# Select pairs supported by both L2 co-expression and L5 protein evidence
selected_pairs <- master |>
  dplyr::filter(
    L2_coexpression %in% TRUE,
    L5_protein %in% TRUE,
    !is.na(lncRNA_transcript),
    !is.na(target_gene_id),
    !is.na(target_gene_name)
  ) |>
  dplyr::distinct(
    lncRNA_transcript,
    lncRNA_gene_name,
    target_gene_id,
    target_gene_name
  ) |>
  dplyr::arrange(
    lncRNA_gene_name,
    lncRNA_transcript,
    target_gene_name
  )

# Stop if no selected pairs are available
if (nrow(selected_pairs) == 0) {
  stop("No pairs with L2_coexpression or L5_protein == TRUE were found in master.")
}

# Identify the transcript identifier column in the transcript abundance matrix
tx_id_col <- names(tx_abundance_clean)[1]

# Extract the sample columns shared by the metadata and both expression matrices
shared_samples <- Reduce(
  intersect,
  list(
    meta$sample,
    colnames(pc_mat),
    names(tx_abundance_clean)
  )
)

# Stop if no common samples are available
if (length(shared_samples) == 0) {
  stop("No shared samples were found across meta, pc_mat and tx_abundance_clean.")
}

# Prepare the transcript-level expression matrix
tx_mat <- tx_abundance_clean |>
  dplyr::select(
    dplyr::all_of(c(tx_id_col, shared_samples))
  ) |>
  dplyr::distinct(
    .data[[tx_id_col]],
    .keep_all = TRUE
  )

# Convert the transcript abundance data into a data frame
tx_mat <- as.data.frame(tx_mat)

# Assign transcript identifiers as rownames
rownames(tx_mat) <- tx_mat[[tx_id_col]]

# Remove the transcript identifier column from the expression matrix
tx_mat[[tx_id_col]] <- NULL

# Convert transcript expression values to a numeric matrix
tx_mat <- as.matrix(tx_mat)

# Ensure the gene-level expression matrix contains only shared samples
pc_mat_shared <- as.matrix(
  pc_mat[, shared_samples, drop = FALSE]
)

# Convert transcript expression values to numeric
storage.mode(tx_mat) <- "numeric"

# Convert gene-level expression values to numeric
storage.mode(pc_mat_shared) <- "numeric"

# Prepare metadata using only samples present in both expression matrices
meta_plot <- meta |>
  dplyr::filter(
    sample %in% shared_samples
  ) |>
  dplyr::mutate(
    day = as.numeric(as.character(day)),
    day_label = factor(
      unname(day_labels[as.character(day)]),
      levels = unname(day_labels[as.character(day_levels)])
    )
  ) |>
  dplyr::arrange(day)

# Stop if any metadata samples are missing from the transcript expression matrix
if (!all(meta_plot$sample %in% colnames(tx_mat))) {
  stop("Some metadata samples are missing from the transcript expression matrix.")
}

# Stop if any metadata samples are missing from the gene expression matrix
if (!all(meta_plot$sample %in% colnames(pc_mat_shared))) {
  stop("Some metadata samples are missing from the gene expression matrix.")
}

# Check whether the differential expression dataframe contains the required columns
required_dap_columns <- c(
  "gene_name",
  "study",
  "log2FC_per_day",
  "FDR"
)

# Stop if any required columns are missing
if (!all(required_dap_columns %in% names(DEG_DAP))) {
  stop("DEG_DAP must contain gene_name, study, log2FC_per_day and FDR.")
}

# Summarize differential expression results by target gene and study
dap_summary <- DEG_DAP |>
  dplyr::filter(
    study %in% study_levels,
    !is.na(gene_name),
    !is.na(log2FC_per_day)
  ) |>
  dplyr::group_by(
    gene_name,
    study
  ) |>
  dplyr::summarise(
    log2FC_per_day = mean(log2FC_per_day),
    FDR = min(FDR, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    FDR = dplyr::if_else(
      is.infinite(FDR),
      NA_real_,
      FDR
    )
  )

# Define a function to calculate mean expression and 95% confidence intervals
calculate_expression_summary <- function(
    expression_matrix,
    feature_id,
    feature_type
) {
  
  # Check whether the requested feature is present in the expression matrix
  if (!feature_id %in% rownames(expression_matrix)) {
    return(NULL)
  }
  
  # Extract expression values for the requested feature and available samples
  expression_values <- expression_matrix[
    feature_id,
    meta_plot$sample,
    drop = TRUE
  ]
  
  # Create a sample-level expression data frame
  expression_df <- tibble::tibble(
    sample = meta_plot$sample,
    day = meta_plot$day,
    day_label = meta_plot$day_label,
    expression = as.numeric(expression_values)
  )
  
  # Transform TPM values using log2(TPM + 1)
  expression_df <- expression_df |>
    dplyr::mutate(
      log2_tpm = log2(expression + 1)
    )
  
  # Calculate the mean, standard deviation and sample size per timepoint
  summary_df <- expression_df |>
    dplyr::filter(
      !is.na(log2_tpm),
      is.finite(log2_tpm)
    ) |>
    dplyr::group_by(
      day,
      day_label
    ) |>
    dplyr::summarise(
      mean_expression = mean(log2_tpm),
      sd_expression = stats::sd(log2_tpm),
      n = dplyr::n(),
      se = sd_expression / sqrt(n),
      t_critical = ifelse(
        n >= min_samples_ci,
        stats::qt(0.975, df = n - 1),
        NA_real_
      ),
      ci_lower = mean_expression - t_critical * se,
      ci_upper = mean_expression + t_critical * se,
      .groups = "drop"
    )
  
  # Add the feature identifier and transcript type
  summary_df <- summary_df |>
    dplyr::mutate(
      feature_id = feature_id,
      feature_type = feature_type
    )
  
  # Return the summarized expression profile
  return(summary_df)
}

# Define a function to generate the expression plot for each pair
plot_pair_expression <- function(
    pair_row,
    show_axis_titles = FALSE,
    show_legend = FALSE
) {
  
  # Extract the lncRNA transcript identifier
  lnc_id <- pair_row$lncRNA_transcript
  
  # Extract the lncRNA gene name
  lnc_name <- pair_row$lncRNA_gene_name
  
  # Extract the protein-coding gene identifier
  target_id <- pair_row$target_gene_id
  
  # Extract the protein-coding gene name
  target_name <- pair_row$target_gene_name
  
  # Calculate the lncRNA transcript expression profile
  lnc_summary <- calculate_expression_summary(
    expression_matrix = tx_mat,
    feature_id = lnc_id,
    feature_type = "lncRNA"
  )
  
  # Calculate the protein-coding gene expression profile
  target_summary <- calculate_expression_summary(
    expression_matrix = pc_mat_shared,
    feature_id = target_id,
    feature_type = "protein_coding"
  )
  
  # Skip pairs for which either feature is unavailable
  if (is.null(lnc_summary) || is.null(target_summary)) {
    return(NULL)
  }
  
  # Combine the two expression profiles
  pair_summary <- dplyr::bind_rows(
    lnc_summary,
    target_summary
  )
  
  # Calculate the maximum lncRNA expression including its confidence intervals
  lnc_max <- max(
    c(lnc_summary$ci_upper, lnc_summary$mean_expression),
    na.rm = TRUE
  )
  
  # Calculate the maximum target expression including its confidence intervals
  target_max <- max(
    c(target_summary$ci_upper, target_summary$mean_expression),
    na.rm = TRUE
  )
  
  # Calculate the scaling factor for the target expression profile
  scale_factor <- ifelse(
    is.finite(lnc_max) &&
      is.finite(target_max) &&
      target_max > 0 &&
      lnc_max > 0,
    lnc_max / target_max,
    1
  )
  
  # Ensure the scaling factor is finite and positive
  if (!is.finite(scale_factor) || scale_factor <= 0) {
    scale_factor <- 1
  }
  
  # Transform target expression values to the lncRNA plotting scale
  pair_summary <- pair_summary |>
    dplyr::mutate(
      plot_mean = dplyr::if_else(
        feature_type == "protein_coding",
        mean_expression * scale_factor,
        mean_expression
      ),
      plot_lower = dplyr::if_else(
        feature_type == "protein_coding",
        ci_lower * scale_factor,
        ci_lower
      ),
      plot_upper = dplyr::if_else(
        feature_type == "protein_coding",
        ci_upper * scale_factor,
        ci_upper
      )
    )
  
  # Define the expression plot
  p <- ggplot2::ggplot(
    pair_summary,
    ggplot2::aes(
      x = day,
      y = plot_mean,
      colour = feature_type,
      fill = feature_type,
      group = feature_type
    )
  ) +
    
    # Add the 95% confidence interval ribbons
    ggplot2::geom_ribbon(
      ggplot2::aes(
        ymin = plot_lower,
        ymax = plot_upper
      ),
      alpha = 0.20,
      colour = NA,
      show.legend = show_legend
    ) +
    
    # Add the expression trajectories
    ggplot2::geom_line(
      linewidth = 0.75,
      show.legend = show_legend
    ) +
    
    # Add points representing the mean expression at each timepoint
    ggplot2::geom_point(
      size = 1.6,
      show.legend = show_legend
    ) +
    
    # Define the expression colors
    ggplot2::scale_colour_manual(
      values = expression_colors,
      breaks = c("protein_coding", "lncRNA"),
      labels = c("Protein-coding gene", "lncRNA transcript"),
      name = NULL
    ) +
    
    # Define the confidence interval colors
    ggplot2::scale_fill_manual(
      values = expression_colors,
      breaks = c("protein_coding", "lncRNA"),
      labels = c("Protein-coding gene", "lncRNA transcript"),
      name = NULL
    ) +
    
    # Define the primary and secondary y axes
    ggplot2::scale_y_continuous(
      name = if (show_axis_titles) {
        "lncRNA log2(TPM + 1)"
      } else {
        NULL
      },
      sec.axis = ggplot2::sec_axis(
        ~ . / scale_factor,
        name = if (show_axis_titles) {
          "Target log2(TPM + 1)"
        } else {
          NULL
        }
      ),
      expand = ggplot2::expansion(
        mult = c(0.05, 0.12)
      )
    ) +
    
    # Define the timepoint axis
    ggplot2::scale_x_continuous(
      breaks = day_levels,
      labels = unname(day_labels[as.character(day_levels)]),
      expand = ggplot2::expansion(
        mult = c(0.02, 0.02)
      )
    ) +
    
    # Define the plot title using only the lncRNA transcript and target gene
    ggplot2::labs(
      x = NULL,
      title = paste0(
        lnc_id,
        " | ",
        target_name
      )
    ) +
    
    # Apply a clean publication-style theme
    ggplot2::theme_classic(
      base_size = 9
    ) +
    
    # Adjust plot text, axes and legend
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 8.5,
        face = "bold",
        colour = "#222222",
        margin = ggplot2::margin(b = 3)
      ),
      axis.title.y.left = ggplot2::element_text(
        size = 8,
        colour = expression_colors["lncRNA"]
      ),
      axis.title.y.right = ggplot2::element_text(
        size = 8,
        colour = expression_colors["protein_coding"]
      ),
      axis.text = ggplot2::element_text(
        size = 7.5,
        colour = "#222222"
      ),
      axis.text.x = ggplot2::element_text(
        size = 7.5,
        colour = "#222222"
      ),
      axis.ticks = ggplot2::element_line(
        colour = "#222222",
        linewidth = 0.3
      ),
      axis.line = ggplot2::element_line(
        colour = "#222222",
        linewidth = 0.35
      ),
      legend.position = if (show_legend) "top" else "none",
      legend.text = ggplot2::element_text(
        size = 8,
        colour = "#222222"
      ),
      legend.key.size = grid::unit(
        3,
        "mm"
      ),
      plot.margin = ggplot2::margin(
        3,
        5,
        3,
        5
      )
    )
  
  # Return the expression plot
  return(p)
}

# Define a function to generate the proteomic barplot for each target gene
plot_pair_proteomics <- function(pair_row) {
  
  # Extract the protein-coding gene name
  target_name <- pair_row$target_gene_name
  
  # Extract the differential expression results for the target gene
  target_dap <- dap_summary |>
    dplyr::filter(
      gene_name == target_name
    )
  
  # Create a fixed three-study template
  study_template <- tibble::tibble(
    study = factor(
      study_levels,
      levels = study_levels
    )
  )
  
  # Join the available differential expression results to the template
  target_dap <- study_template |>
    dplyr::left_join(
      target_dap |>
        dplyr::mutate(
          study = factor(
            study,
            levels = study_levels
          )
        ),
      by = "study"
    ) |>
    dplyr::mutate(
      log2FC_per_day = dplyr::coalesce(
        log2FC_per_day,
        0
      ),
      significance = dplyr::case_when(
        is.na(FDR) ~ NA_character_,
        FDR < 0.001 ~ "***",
        FDR < 0.01 ~ "**",
        FDR < 0.05 ~ "*",
        FDR >= 0.05 ~ "ns"
      )
    )
  
  # Calculate the annotation offset based on the data range
  annotation_offset <- max(
    abs(target_dap$log2FC_per_day),
    na.rm = TRUE
  ) * 0.10
  
  # Use a minimum offset when all values are zero
  if (!is.finite(annotation_offset) || annotation_offset == 0) {
    annotation_offset <- 0.10
  }
  
  # Define annotation positions above or below each bar
  target_dap <- target_dap |>
    dplyr::mutate(
      label_y = dplyr::if_else(
        log2FC_per_day >= 0,
        log2FC_per_day + annotation_offset,
        log2FC_per_day - annotation_offset
      )
    )
  
  # Define the proteomic barplot
  p <- ggplot2::ggplot(
    target_dap,
    ggplot2::aes(
      x = study,
      y = log2FC_per_day
    )
  ) +
    
    # Add the differential expression bars
    ggplot2::geom_col(
      width = 0.62,
      fill = dap_bar_color,
      colour = "white",
      linewidth = 0.25
    ) +
    
    # Add significance labels above or below the bars
    ggplot2::geom_text(
      data = target_dap |>
        dplyr::filter(
          !is.na(significance)
        ),
      ggplot2::aes(
        x = study,
        y = label_y,
        label = significance
      ),
      size = 3,
      colour = "#222222",
      fontface = "bold"
    ) +
    
    # Add a horizontal reference line at zero
    ggplot2::geom_hline(
      yintercept = 0,
      linewidth = 0.35,
      colour = "#555555"
    ) +
    
    # Preserve all three study positions
    ggplot2::scale_x_discrete(
      limits = study_levels,
      drop = FALSE
    ) +
    
    # Define the differential expression axis
    ggplot2::scale_y_continuous(
      name = "log2FC",
      expand = ggplot2::expansion(
        mult = c(0.18, 0.25)
      )
    ) +
    
    # Define the plot labels
    ggplot2::labs(
      x = NULL
    ) +
    
    # Apply a clean publication-style theme
    ggplot2::theme_classic(
      base_size = 8
    ) +
    
    # Adjust plot text and axes
    ggplot2::theme(
      axis.title.y = ggplot2::element_text(
        size = 8,
        colour = "#222222"
      ),
      axis.text.x = ggplot2::element_text(
        size = 7.5,
        colour = "#222222",
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = ggplot2::element_text(
        size = 7,
        colour = "#222222"
      ),
      axis.ticks = ggplot2::element_line(
        colour = "#222222",
        linewidth = 0.3
      ),
      axis.line = ggplot2::element_line(
        colour = "#222222",
        linewidth = 0.35
      ),
      plot.margin = ggplot2::margin(
        3,
        5,
        3,
        5
      )
    )
  
  # Return the proteomic barplot
  return(p)
}

# Define a function to combine expression and proteomic plots for each pair
plot_complete_pair <- function(
    pair_row,
    show_axis_titles = FALSE,
    show_legend = FALSE
) {
  
  # Generate the expression trajectory plot
  p_expression <- plot_pair_expression(
    pair_row = pair_row,
    show_axis_titles = show_axis_titles,
    show_legend = show_legend
  )
  
  # Skip pairs for which expression data were unavailable
  if (is.null(p_expression)) {
    return(NULL)
  }
  
  # Generate the proteomic validation barplot
  p_proteomics <- plot_pair_proteomics(
    pair_row = pair_row
  )
  
  # Combine the expression and proteomic plots horizontally
  p_combined <- patchwork::wrap_plots(
    p_expression,
    p_proteomics,
    ncol = 2,
    widths = c(2.5, 1)
  )
  
  # Return the combined pair plot
  return(p_combined)
}

# Generate the expression and proteomic plots for all selected pairs
pair_plots <- purrr::map(
  seq_len(nrow(selected_pairs)),
  function(i) {
    plot_complete_pair(
      pair_row = selected_pairs[i, , drop = FALSE],
      show_axis_titles = i == 1,
      show_legend = i == 1
    )
  }
)

# Remove pairs for which expression data were unavailable
pair_plots <- purrr::compact(pair_plots)

# Stop if no complete expression profiles could be generated
if (length(pair_plots) == 0) {
  stop("No complete expression profiles could be generated for the selected pairs.")
}

# Combine all pair plots vertically into one figure
p_L2_L5_multiomic <- patchwork::wrap_plots(
  pair_plots,
  ncol = 1
)

# Display the combined figure
print(p_L2_L5_multiomic)

# Save the combined figure as a vector PDF
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/cis_act_L2_L5_multiomic.pdf",
  plot = p_L2_L5_multiomic,
  width = 3.5,
  height = 5.5
)


# 33. Locus correlation plot ---------------------------------------------------
# Identify lncRNA transcripts with at least one pair supported by both evidence layers
eligible_lncRNAs <- master |>
  dplyr::filter(
    L2_coexpression %in% TRUE,
    L5_protein %in% TRUE,
    !is.na(lncRNA_transcript)
  ) |>
  dplyr::distinct(
    lncRNA_transcript
  )

# Stop if no lncRNA transcripts meet both evidence criteria
if (nrow(eligible_lncRNAs) == 0) {
  stop("No lncRNA transcripts have at least one pair with both L2_coexpression and L5_protein == TRUE.")
}

# Retrieve transcript strand information from the annotation table
transcript_strand <- transcript_annotation |>
  dplyr::select(
    lncRNA_transcript = transcript_name,
    strand
  ) |>
  dplyr::distinct(
    lncRNA_transcript,
    .keep_all = TRUE
  )

# Calculate the signed distance from the lncRNA TSS to the target-gene TSS
signed_distance_tbl <- master |>
  dplyr::left_join(
    gene_pos |>
      dplyr::select(
        target_gene_id = gene_id,
        target_tss = tss
      ),
    by = "target_gene_id"
  ) |>
  dplyr::left_join(
    lnc_tbl |>
      dplyr::select(
        lncRNA_transcript,
        lnc_tss
      ),
    by = "lncRNA_transcript"
  ) |>
  dplyr::left_join(
    transcript_strand,
    by = "lncRNA_transcript"
  ) |>
  dplyr::mutate(
    signed_TSS_distance_kb = (target_tss - lnc_tss) / 1000,
    facet_label = dplyr::if_else(
      !is.na(strand),
      paste0(lncRNA_transcript, " (", strand, ")"),
      lncRNA_transcript
    )
  )

# Retain all genomic pairs belonging to eligible lncRNA transcripts
panel_33_data <- signed_distance_tbl |>
  dplyr::semi_join(
    eligible_lncRNAs,
    by = "lncRNA_transcript"
  ) |>
  dplyr::filter(
    is.finite(signed_TSS_distance_kb),
    is.finite(rho),
    !is.na(pair_class)
  ) |>
  dplyr::mutate(
    lncRNA_transcript = factor(
      lncRNA_transcript,
      levels = sort(unique(lncRNA_transcript))
    ),
    pair_class = factor(
      pair_class,
      levels = names(pair_cols)
    ),
    facet_label = factor(
      facet_label,
      levels = unique(facet_label[order(lncRNA_transcript)])
    ),
    L2_highlight = factor(
      pair_class == "neighbor" & L2_coexpression %in% TRUE,
      levels = c(FALSE, TRUE),
      labels = c("Other pairs", "L2-positive neighbors")
    )
  )

# Stop if no valid genomic pairs are available for the selected transcripts
if (nrow(panel_33_data) == 0) {
  stop("No valid genomic pairs were available for the selected lncRNA transcripts.")
}

# Prepare labels for neighboring genes supported by L2 co-expression
panel_33_labels <- panel_33_data |>
  dplyr::filter(
    pair_class == "neighbor",
    L2_coexpression %in% TRUE,
    !is.na(target_gene_name),
    target_gene_name != ""
  )

# Count the number of transcript panels to determine the output height
n_facets_33 <- dplyr::n_distinct(
  panel_33_data$facet_label
)

# Define the locus correlation plot
plot_33 <- ggplot2::ggplot(
  panel_33_data,
  ggplot2::aes(
    x = signed_TSS_distance_kb,
    y = rho,
    shape = pair_class,
    fill = L2_highlight
  )
) +
  
  # Add the horizontal reference line at zero correlation
  ggplot2::geom_hline(
    yintercept = 0,
    linewidth = 0.4,
    colour = "grey65"
  ) +
  
  # Add the vertical reference line at the lncRNA TSS
  ggplot2::geom_vline(
    xintercept = 0,
    linewidth = 0.4,
    linetype = "dashed",
    colour = "grey65"
  ) +
  
  # Plot genomic pairs using rasterized points
  ggrastr::geom_point_rast(
    size = 2.2,
    alpha = 0.9,
    stroke = 0.35,
    colour = "#333333",
    raster.dpi = 600
  ) +
  
  # Label neighboring genes supported by L2 co-expression
  ggplot2::geom_text(
    data = panel_33_labels,
    ggplot2::aes(
      label = target_gene_name
    ),
    size = 2.5,
    fontface = "bold",
    colour = "#222222",
    vjust = -0.7,
    check_overlap = TRUE,
    show.legend = FALSE
  ) +
  
  # Arrange transcript panels vertically
  ggplot2::facet_wrap(
    ~ facet_label,
    ncol = 1,
    scales = "free_x"
  ) +
  
  # Define point shapes according to genomic pair class
  ggplot2::scale_shape_manual(
    values = c(
      "antisense_overlap" = 21,
      "divergent" = 22,
      "sense_overlap" = 23,
      "neighbor" = 24
    ),
    drop = FALSE
  ) +
  
  # Highlight only neighboring pairs supported by L2 co-expression
  ggplot2::scale_fill_manual(
    values = c(
      "Other pairs" = "white",
      "L2-positive neighbors" = "#477A91"
    ),
    breaks = c(
      "Other pairs",
      "L2-positive neighbors"
    ),
    name = "Co-expression evidence"
  ) +
  
  # Define the correlation axis
  ggplot2::scale_y_continuous(
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    expand = ggplot2::expansion(
      mult = c(0.03, 0.15)
    )
  ) +
  
  # Define plot labels
  ggplot2::labs(
    x = "Signed TSS distance (kb)",
    y = expression(rho),
    shape = "Pair class",
    fill = NULL
  ) +
  
  # Ensure the fill legend displays the intended colors
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      order = 1,
      override.aes = list(
        shape = 21,
        fill = c("white", "#477A91"),
        colour = "#333333",
        alpha = 1
      )
    ),
    shape = ggplot2::guide_legend(
      order = 2,
      override.aes = list(
        fill = "white",
        colour = "#333333",
        alpha = 1
      )
    )
  ) +
  
  # Apply the same base typography as the reference plot
  ggplot2::theme_classic(
    base_size = 10
  ) +
  
  # Adjust facet appearance, axes and legend
  ggplot2::theme(
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 9,
      colour = "#222222"
    ),
    legend.text = ggplot2::element_text(
      size = 9,
      colour = "#222222"
    ),
    legend.key = ggplot2::element_blank(),
    legend.spacing.y = grid::unit(2, "mm"),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      colour = "#222222",
      hjust = 0
    ),
    axis.text.x = ggplot2::element_text(
      colour = "#222222"
    ),
    axis.text.y = ggplot2::element_text(
      colour = "#222222"
    ),
    axis.title = ggplot2::element_text(
      colour = "#222222"
    ),
    axis.line = ggplot2::element_line(
      linewidth = 0.4
    ),
    axis.ticks = ggplot2::element_line(
      linewidth = 0.4
    ),
    panel.spacing.y = grid::unit(4, "mm"),
    plot.margin = ggplot2::margin(
      4,
      8,
      5,
      5
    )
  )

# Display the plot
print(plot_33)

# Save the plot with a height proportional to the number of transcript panels
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/cis_act_locus_corr.pdf",
  plot = plot_33,
  width = 4.5,
  height = 4)