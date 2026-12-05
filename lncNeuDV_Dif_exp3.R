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


# 1. Upload data ---------------------------------------------------------------
# Reading tx-level RDS
se <- readRDS("/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_tx_full.rds")

# Reading gene-level RDS
se_gene <- readRDS("/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_gene_full.rds")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")


# 2. Collecting TPM and raw counts ---------------------------------------------
# Working w/ a mirror
test <- se

# Squash Technical Reps (collapsed)
test <- fishpond::scaleInfReps(test)

# Filtering rows
test <- fishpond::labelKeep(test, minCount = 10, minN = 3)
test <- test[mcols(test)$keep,]

# Accessing normalized counts with replicates collapsed
tx_norm_counts <- assay(test, "abundance")

# Summerizing reference table (Necessary for gene leve analysis)
tx2gene_small <- txtogene_vh48 %>%
  dplyr::select(transcript_id, transcript_name) %>%
  dplyr::distinct()

# Transfering rownames to column
tx_norm_counts <- as.data.frame(tx_norm_counts)
tx_norm_counts <- rownames_to_column(tx_norm_counts)

# Indexing transcript name to norm 
tx_norm_counts_named <- left_join(tx_norm_counts, tx2gene_small, 
                                  by = c("rowname"="transcript_id"))

# Recoding rownames
rownames(tx_norm_counts_named) <- tx_norm_counts_named$transcript_name

# Deleting other columns
tx_norm_counts_named <- tx_norm_counts_named[, !(names(tx_norm_counts_named) %in% 
                                                   c("rowname", "transcript_name"))]

# Saving results
write.csv(tx_norm_counts_named, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv", 
          row.names = T)

# Accessing raw counts with replicates collapsed
raw_norm_counts <- assay(test, "counts")

# Summerizing reference table (Necessary for gene leve analysis)
tx2gene_small <- txtogene_vh48 %>%
  dplyr::select(transcript_id, transcript_name) %>%
  dplyr::distinct()

# Transfering rownames to column
raw_norm_counts <- as.data.frame(raw_norm_counts)
raw_norm_counts <- rownames_to_column(raw_norm_counts)

# Indexing transcript name to norm 
raw_norm_counts_named <- left_join(raw_norm_counts, tx2gene_small, 
                                  by = c("rowname"="transcript_id"))

# Recoding rownames
rownames(raw_norm_counts_named) <- raw_norm_counts_named$transcript_name

# Deleting other columns
raw_norm_counts_named <- raw_norm_counts_named[, !(names(raw_norm_counts_named) %in% 
                                                   c("rowname", "transcript_name"))]

# Saving results
write.csv(raw_norm_counts_named, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_raw_counts.csv", 
          row.names = T)


# 3. (gene-level) differential expression test ---------------------------------
# Working with a mirror
test <- se_gene

# Helper function to subset by cell_type pair
subset_se <- function(se, cond1, cond2) {
  # Subset samples to the two conditions being compared
  selected <- se[, se$cell_type %in% c(cond1, cond2)]
  
  # Set condition levels in the desired comparison order
  selected$cell_type <- factor(
    selected$cell_type,
    levels = c(cond1, cond2)
  )
  
  # Drop unused condition levels
  selected$cell_type <- droplevels(selected$cell_type)
  
  return(selected)
}

# Define pairwise comparisons
SE_list <- list(
  D0_D37  = subset_se(test, "D0",  "D37"),
  D0_D09  = subset_se(test, "D0",  "D09"),
  D0_D04  = subset_se(test, "D0",  "D04"),
  D09_D37 = subset_se(test, "D09", "D37"),
  D04_D09 = subset_se(test, "D04", "D09")
)

# Clean gene annotation dictionary
txtogene_vh48_clean <- txtogene_vh48 %>%
  dplyr::select(gene_id, gene_name) %>%
  dplyr::distinct()

# Function to process one SE object
run_swish_SE <- function(
    se_obj,
    se_name,
    txtogene_df
) {
  # Squash technical replicates and scale inferential replicates
  se_obj <- fishpond::scaleInfReps(se_obj)
  
  # Filter genes after subsetting and scaling
  se_obj <- fishpond::labelKeep(
    se_obj,
    minCount = 10,
    minN = 3
  )
  
  # Retain genes passing the filtering criteria
  se_obj <- se_obj[S4Vectors::mcols(se_obj)$keep, ]
  
  # Differential expression adjusted for cell-line identity
  se_obj <- fishpond::swish(
    se_obj,
    x = "cell_type",
    cov = "cell_line"
  )
  
  # Collect DET results
  DEG_results <- S4Vectors::mcols(se_obj) %>%
    as.data.frame() %>%
    tibble::as_tibble()
  
  # Merge gene annotations
  DEG_results_dic <- DEG_results %>%
    dplyr::left_join(txtogene_df, by = "gene_id") %>%
    dplyr::mutate(comparison = se_name)
  
  return(DEG_results_dic)
}

# Run the analysis independently for each comparison
DEG_list <- lapply(
  names(SE_list),
  function(se_name) {
    run_swish_SE(
      se_obj = SE_list[[se_name]],
      se_name = se_name,
      txtogene_df = txtogene_vh48_clean
    )
  }
)

# Preserve comparison names
names(DEG_list) <- names(SE_list)

# Combine results from all comparisons
DEG_all <- dplyr::bind_rows(DEG_list)

# Select output columns
DEG_all <- DEG_all %>%
  dplyr::select(1, 3, 6, 7, 8, 9, 10, 11)

# Save results
write.csv(
  DEG_all,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_full.csv",
  row.names = FALSE
)

# 4. edgeR for trajectory test ------------------------------------------------
# Read raw counts df
raw_counts <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_raw_counts.csv"
)

# Reading metadata
meta_df <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv"
) |>
  dplyr::select(cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()

# Create a copy of the metadata
metadata <- as.data.frame(meta_df)

# Match metadata to the count matrix columns
metadata <- metadata[match(colnames(raw_counts)[-1], metadata$names), ]

# Check that metadata and counts are in the same order
stopifnot(all(metadata$names == colnames(raw_counts)[-1]))

# Create a numeric representation of differentiation day
metadata$day_num <- c(
  D0 = 0,
  D04 = 4,
  D09 = 9,
  D37 = 37
)[metadata$cell_type]

# Convert variables to factors
metadata$cell_line <- factor(metadata$cell_line)
metadata$sex <- factor(metadata$sex)

# Create the count matrix
counts <- as.matrix(raw_counts[, -1])

# Assign transcript IDs as row names
rownames(counts) <- raw_counts[[1]]

# Convert to integer mode
storage.mode(counts) <- "integer"

# Create the DGEList object
dge <- edgeR::DGEList(counts = counts)

# Build the design matrix using a linear effect of differentiation time
design <- model.matrix(
  ~ cell_line + day_num,
  data = metadata
)

# Filter lowly expressed transcripts
keep <- edgeR::filterByExpr(
  y = dge,
  design = design
)

# Keep expressed transcripts
dge <- dge[keep, , keep.lib.sizes = FALSE]

# Calculate TMM normalization factors
dge <- edgeR::calcNormFactors(dge)

# Estimate dispersions
dge <- edgeR::estimateDisp(
  y = dge,
  design = design
)

# Fit the quasi-likelihood GLM
fit <- edgeR::glmQLFit(
  y = dge,
  design = design
)

# Test the effect of differentiation time
qlf <- edgeR::glmQLFTest(
  fit,
  coef = "day_num"
)

# Extract all differential expression results
de_results <- edgeR::topTags(
  qlf,
  n = Inf,
  sort.by = "PValue"
)$table

# Add transcript names as a column
de_results <- tibble::rownames_to_column(
  de_results,
  "transcript_name"
)

# Rename the logFC column
de_results <- dplyr::rename(
  de_results,
  logFC_per_day = logFC
)

# Calculate the estimated log2FC between D37 and D0
de_results <- dplyr::mutate(
  de_results,
  logFC_D37_vs_D0 = logFC_per_day * 37
)

# Order by FDR
de_results <- dplyr::arrange(
  de_results,
  FDR
)

# Extract significant transcripts
de_sig <- dplyr::filter(
  de_results,
  FDR < 0.05
)

# Display significant transcripts
head(de_sig)

# Saving results
write.csv(de_results, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_edgeR_full.csv"
          )

