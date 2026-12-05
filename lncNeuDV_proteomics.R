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
library(limma)


# 1. Uploading supporting files ------------------------------------------------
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

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Summerizing reference table (Necessary for gene leve analysis)
tx2gene_small <- txtogene_vh48 %>%
  dplyr::select(gene_id, gene_name) %>%
  dplyr::distinct()


# 2. Prepare gene-level transcriptomic data ------------------------------------
# Reading gene-level RDS
se_gene <- readRDS("/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_gene_full.rds")

# Working w/ a mirror
x <- se_gene

# Squash Technical Reps (collapsed)
x <- fishpond::scaleInfReps(x)

# Filtering rows
x <- fishpond::labelKeep(x, minCount = 10, minN = 3)
x <- x[mcols(x)$keep,]

# Accessing normalized counts with replicates collapsed
gene_norm_counts <- assay(x, "abundance")

# Transfering rownames to column
gene_norm_counts <- as.data.frame(gene_norm_counts)
gene_norm_counts <- rownames_to_column(gene_norm_counts, var = "gene_id")

# Saving results
write.csv(gene_norm_counts, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/gene_norm_counts.csv", 
          row.names = F)

# Accessing raw counts with replicates collapsed
raw_norm_counts <- assay(x, "counts")

# Transfering rownames to column
raw_norm_counts <- as.data.frame(raw_norm_counts)
raw_norm_counts <- rownames_to_column(raw_norm_counts, var = "gene_id")

# Saving results
write.csv(raw_norm_counts, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/gene_raw_counts.csv", 
          row.names = F)


# 3. DEG by edgeR --------------------------------------------------------------
# Upload raw counts
raw_counts <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/gene_raw_counts.csv"
)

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
  "gene_id"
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

# Indexing transcript name to norm 
de_results <- left_join(de_results, tx2gene_small, 
                        by = "gene_id")

# Extract significant transcripts
de_sig <- dplyr::filter(
  de_results,
  FDR < 0.05
)

# Display significant transcripts
head(de_sig)

# Saving results
write.csv(de_results, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_edgeR_full.csv"
)


# 4. Prepare proteomic files ---------------------------------------------------
# Read metadata
sample_metadata <-
  read.csv(
    "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/SAMPLE_METADATA_ALL.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

# MSV000087961
msv87961 <-
  read.csv(
    "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/MSV000087961_GENE_NATIVE_LOG2_MEDIAN_MATRIX.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

# PXD056356 / MSV000095985
pxd056356 <-
  read.csv(
    "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/PXD056356_MSV000095985_GENE_NATIVE_LOG2_MEDIAN_MATRIX.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

# Inspect
head(msv87961)
head(pxd056356)
head(sample_metadata)

# Convert dataframes to numeric matrices
prepare_matrix <- function(df) {
  gene_id <- df$Gene
  mat <-
    df %>%
    dplyr::select(-Gene) %>%
    as.matrix()
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gene_id
  return(mat)
}

# Apply function
mat_msv87961 <-
  prepare_matrix(msv87961)

mat_pxd056356 <-
  prepare_matrix(pxd056356)


# 5. limma for MSV000087961 ----------------------------------------------------
# Select metadata belonging only to MSV000087961
metadata_msv87961 <-
  sample_metadata %>%
  dplyr::filter(
    Dataset == "MSV000087961"
  )


# Reorder metadata to exactly match the order of matrix columns
metadata_msv87961 <-
  metadata_msv87961[
    match(
      colnames(mat_msv87961),
      metadata_msv87961$Sample_ID
    ),
    ,
    drop = FALSE
  ]

# Convert developmental day to numeric
metadata_msv87961$day_num <-
  as.numeric(
    metadata_msv87961$Day
  )

# Build the design matrix with developmental day as a continuous variable
design_msv87961 <-
  stats::model.matrix(
    ~ day_num,
    data = metadata_msv87961
  )

# Fit the linear model to the proteomic expression matrix
fit_msv87961 <-
  limma::lmFit(
    mat_msv87961,
    design_msv87961
  )

# Apply empirical Bayes moderation to the fitted model
fit_msv87961 <-
  limma::eBayes(
    fit_msv87961
  )

# Extract the developmental-time effect
msv87961_results <-
  limma::topTable(
    fit_msv87961,
    coef = "day_num",
    number = Inf,
    sort.by = "none"
  )

# Add gene identifiers as a column
msv87961_results$Gene <-
  rownames(msv87961_results)

# Reorder columns so Gene is first
msv87961_results <-
  msv87961_results %>%
  dplyr::select(
    Gene,
    dplyr::everything()
  )

# Display the first results
head(msv87961_results)


# 6. limma for PXD056356/MSV000095985 ------------------------------------------
# Select metadata belonging only to PXD056356/MSV000095985
metadata_pxd056356 <-
  sample_metadata %>%
  dplyr::filter(
    Dataset == "PXD056356_MSV000095985"
  )

# Reorder metadata to exactly match matrix columns
metadata_pxd056356 <-
  metadata_pxd056356[
    match(
      colnames(mat_pxd056356),
      metadata_pxd056356$Sample_ID
    ),
    ,
    drop = FALSE
  ]

# Convert developmental day to numeric
metadata_pxd056356$day_num <-
  as.numeric(
    metadata_pxd056356$Day
  )

# Count missing values in each sample
colSums(
  is.na(
    mat_pxd056356
  )
)

# Define the minimum number of observed replicates required at each timepoint
min_replicates <-
  2

# Identify genes with at least two observed biological replicates at every
# developmental timepoint
keep_pxd056356 <-
  apply(
    mat_pxd056356,
    1,
    function(x) {
      
      all(
        tapply(
          !is.na(x),
          metadata_pxd056356$day_num,
          sum
        ) >= min_replicates
      )
      
    }
  )

# Filter the proteomic matrix
mat_pxd056356_filtered <-
  mat_pxd056356[
    keep_pxd056356,
    ,
    drop = FALSE
  ]

# Build the design matrix with developmental day as a continuous variable
design_pxd056356 <-
  stats::model.matrix(
    ~ day_num,
    data = metadata_pxd056356
  )

# Fit the linear model to the filtered proteomic matrix
fit_pxd056356 <-
  limma::lmFit(
    mat_pxd056356_filtered,
    design_pxd056356
  )

# Apply empirical Bayes moderation
fit_pxd056356 <-
  limma::eBayes(
    fit_pxd056356
  )

# Extract the developmental-time effect
pxd056356_results <-
  limma::topTable(
    fit_pxd056356,
    coef = "day_num",
    number = Inf,
    sort.by = "none"
  )

# Add gene identifiers
pxd056356_results$Gene <-
  rownames(pxd056356_results)

# Reorder columns so Gene is first
pxd056356_results <-
  pxd056356_results %>%
  dplyr::select(
    Gene,
    dplyr::everything()
  )

# Display the first results
head(pxd056356_results)


# 7. Adjusting outputs ---------------------------------------------------------
# For MSV000087961
msv87961_results_adj <-
  msv87961_results %>%
  dplyr::rename(
    log2FC_per_day = logFC,
    PValue = P.Value,
    FDR = adj.P.Val,
    gene_name = Gene
  )


# For PXD056356
pxd056356_results_adj <-
  pxd056356_results %>%
  dplyr::rename(
    log2FC_per_day = logFC,
    PValue = P.Value,
    FDR = adj.P.Val,
    gene_name = Gene
  )

# Save complete MSV000087961 limma results
utils::write.csv(
  msv87961_results_adj,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/MSV000087961_DEG_all.csv",
  row.names = FALSE
)


# Save complete PXD056356 limma results
utils::write.csv(
  pxd056356_results_adj,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/PXD056356_MSV000095985_DEG_all.csv",
  row.names = FALSE
)


# 8. Correlation overall comparison --------------------------------------------
# Upload files
DEG_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_edgeR_full.csv")
MSV87961_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/MSV000087961_DEG_all.csv")
PXD056356_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/PXD056356_MSV000095985_DEG_all.csv")

# Adjusting cols
DEG_full <-
  DEG_full %>%
  dplyr::rename(
    log2FC_per_day = logFC_per_day
  )

# Put DET dataframes in a named list
DEG_list <- list(
  GSE249035 = DEG_full,
  MSV087961 = MSV87961_full,
  MSV095985 = PXD056356_full
)

# Bind rows and add accession
DEG_full_df <- purrr::map2_dfr(
  DEG_list,
  names(DEG_list),
  ~ .x |>
    dplyr::mutate(accession = .y, .before = 1)
)

# Removing cols
DEG_full_df <- DEG_full_df %>%
  dplyr::select(-c(2, 3, 5, 6, 9, 11, 12, 13))

# Save
write.csv(DEG_full_df, 
          "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_protein_validation.csv",
          row.names = F)

# Select gene name, log2FC per day and FDR from transcriptomic results
DEG <-
  DEG_full %>%
  dplyr::select(
    gene_name,
    FDR,
    logFC_per_day
  )

# Select gene name, log2FC per day and FDR from MSV000087961 results
MSV87961 <-
  MSV87961_full %>%
  dplyr::select(
    gene_name,
    FDR,
    log2FC_per_day
  )

# Select gene name, log2FC per day and FDR from PXD056356 results
PXD056356 <-
  PXD056356_full %>%
  dplyr::select(
    gene_name,
    FDR,
    log2FC_per_day
  )

# Filter transcriptomic results by FDR
DEG_sig <-
  DEG %>%
  dplyr::filter(
    FDR < 0.05
  )

# Filter MSV000087961 proteomic results by FDR
MSV87961_sig <-
  MSV87961 %>%
  dplyr::filter(
    FDR < 0.05
  )

# Filter PXD056356 proteomic results by FDR
PXD056356_sig <-
  PXD056356 %>%
  dplyr::filter(
    FDR < 0.05
  )

# Rename transcriptomic log2FC and FDR columns
DEG_sig <-
  DEG_sig %>%
  dplyr::rename(
    RNA_log2FC_per_day = logFC_per_day,
    RNA_FDR = FDR
  )

# Rename MSV000087961 proteomic log2FC and FDR columns
MSV87961_sig <-
  MSV87961_sig %>%
  dplyr::rename(
    Protein_log2FC_per_day = log2FC_per_day,
    Protein_FDR = FDR
  )

# Rename PXD056356 proteomic log2FC and FDR columns
PXD056356_sig <-
  PXD056356_sig %>%
  dplyr::rename(
    Protein_log2FC_per_day = log2FC_per_day,
    Protein_FDR = FDR
  )

# Merge significant transcriptomic and proteomic genes
RNA_protein_MSV87961 <-
  DEG_sig %>%
  dplyr::inner_join(
    MSV87961_sig,
    by = "gene_name"
  )

# Display number of overlapping significant genes
nrow(RNA_protein_MSV87961)

# Display merged data
head(RNA_protein_MSV87961)

# Calculate Pearson correlation
cor_MSV87961 <-
  stats::cor.test(
    RNA_protein_MSV87961$RNA_log2FC_per_day,
    RNA_protein_MSV87961$Protein_log2FC_per_day,
    method = "pearson"
  )

# Display Pearson correlation results
cor_MSV87961

# Merge significant transcriptomic and proteomic genes
RNA_protein_PXD056356 <-
  DEG_sig %>%
  dplyr::inner_join(
    PXD056356_sig,
    by = "gene_name"
  )

# Display number of overlapping significant genes
nrow(RNA_protein_PXD056356)

# Display merged data
head(RNA_protein_PXD056356)

# Calculate Pearson correlation
cor_PXD056356 <-
  stats::cor.test(
    RNA_protein_PXD056356$RNA_log2FC_per_day,
    RNA_protein_PXD056356$Protein_log2FC_per_day,
    method = "pearson"
  )

# Display Pearson correlation results
cor_PXD056356

# Create scatter plot
p_MSV87961 <-
  ggplot2::ggplot(
    RNA_protein_MSV87961,
    ggplot2::aes(
      x = RNA_log2FC_per_day,
      y = Protein_log2FC_per_day
    )
  ) +
  
  # Add individual genes as rasterized points
  ggrastr::geom_point_rast(
    size = 2.2,
    alpha = 0.7,
    color = "#646F4B",
    raster.dpi = 100
  ) +
  
  # Add linear regression line
  ggplot2::geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 0.8
  ) +
  
  # Add Pearson correlation and P value
  ggpubr::stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  # Define axis labels
  ggplot2::labs(
    x = "RNA log2FC per day",
    y = "Protein log2FC per day",
    subtitle = "MSV000087961"
  ) +
  
  # Apply classic theme
  ggplot2::theme_classic(
    base_size = 12
  )

# Create scatter plot
p_PXD056356 <-
  ggplot2::ggplot(
    RNA_protein_PXD056356,
    ggplot2::aes(
      x = RNA_log2FC_per_day,
      y = Protein_log2FC_per_day
    )
  ) +
  
  # Add individual genes as rasterized points
  ggrastr::geom_point_rast(
    size = 2.2,
    alpha = 0.7,
    color = "#646F4B",
    raster.dpi = 100
  ) +
  
  # Add linear regression line
  ggplot2::geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 0.8
  ) +
  
  # Add Pearson correlation and P value
  ggpubr::stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 4
  ) +
  
  # Define axis labels
  ggplot2::labs(
    x = "RNA log2FC per day",
    y = "Protein log2FC per day",
    subtitle = "MSV000095985"
  ) +
  
  # Apply classic theme
  ggplot2::theme_classic(
    base_size = 12
  )

# Display MSV000087961 plot
p_MSV87961

# Display PXD056356 plot
p_PXD056356

# Combine plots
p_panel <- p_MSV87961 + p_PXD056356 +
  patchwork::plot_layout(ncol = 2)

# Display
p_panel

# Save
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/valid_prot_correlation.pdf",
  plot = p_panel,
  width = 5,
  height = 2.5
)


# 9. Overlap overall comparison ------------------------------------------------
# Read edgeR transcriptomic results
GSE249035_DET <-
  readr::read_csv(
    "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DEG_edgeR_full.csv"
  )

# Read MSV000087961 limma proteomic results
MSV87961_DET <-
  readr::read_csv(
    "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/MSV000087961_DEG_all.csv"
  )

# Read PXD056356/MSV000095985 limma proteomic results
PXD056356_DET <-
  readr::read_csv(
    "/home/allanca/neurodev_proj/neurodev_data/GSE249035/proteomics/PXD056356_MSV000095985_DEG_all.csv"
  )

# Filter significant results
# Transcriptomic genes
GSE249035_sig <-
  GSE249035_DET %>%
  dplyr::filter(
    FDR < 0.05
  ) %>%
  dplyr::rename(
    logFC = logFC_per_day
  ) %>%
  dplyr::select(
    gene_name,
    logFC
  )

# MSV000087961 proteins
MSV87961_sig <-
  MSV87961_DET %>%
  dplyr::filter(
    FDR < 0.05
  ) %>%
  dplyr::rename(
    logFC = log2FC_per_day
  ) %>%
  dplyr::select(
    gene_name,
    logFC
  )

# PXD056356/MSV000095985 proteins
PXD056356_sig <-
  PXD056356_DET %>%
  dplyr::filter(
    FDR < 0.05
  ) %>%
  dplyr::rename(
    logFC = log2FC_per_day
  ) %>%
  dplyr::select(
    gene_name,
    logFC
  )

# Number of significant results
n_main <-
  nrow(
    GSE249035_sig
  )

n_MSV87961 <-
  nrow(
    MSV87961_sig
  )

n_PXD056356 <-
  nrow(
    PXD056356_sig
  )

# MSV000087961 vs GSE249035
comp_MSV87961 <-
  dplyr::inner_join(
    GSE249035_sig,
    MSV87961_sig,
    by = "gene_name",
    suffix = c(
      "_main",
      "_val"
    )
  )

# Number of shared significant genes
n_shared_MSV87961 <-
  nrow(
    comp_MSV87961
  )

# % of PRIMARY transcriptomic DETs also significant in MSV87961
overlap_main_MSV87961 <-
  n_shared_MSV87961 /
  n_main

# % of MSV87961 DETs also significant in the PRIMARY transcriptomic dataset
overlap_val_MSV87961 <-
  n_shared_MSV87961 /
  n_MSV87961

# Directional concordance among shared significant genes
concordance_MSV87961 <-
  mean(
    sign(
      comp_MSV87961$logFC_main
    ) ==
      sign(
        comp_MSV87961$logFC_val
      ),
    na.rm = TRUE
  )

# PXD056356/MSV000095985 vs GSE249035
comp_PXD056356 <-
  dplyr::inner_join(
    GSE249035_sig,
    PXD056356_sig,
    by = "gene_name",
    suffix = c(
      "_main",
      "_val"
    )
  )

# Number of shared significant genes
n_shared_PXD056356 <-
  nrow(
    comp_PXD056356
  )

# % of PRIMARY transcriptomic DETs also significant in PXD056356
overlap_main_PXD056356 <-
  n_shared_PXD056356 /
  n_main

# % of PXD056356 DETs also significant in the PRIMARY transcriptomic dataset
overlap_val_PXD056356 <-
  n_shared_PXD056356 /
  n_PXD056356

# Directional concordance among shared significant genes
concordance_PXD056356 <-
  mean(
    sign(
      comp_PXD056356$logFC_main
    ) ==
      sign(
        comp_PXD056356$logFC_val
      ),
    na.rm = TRUE
  )

# Display exact values
cat(
  "\nMSV087961:\n",
  "Primary DETs:", n_main, "\n",
  "Validation DETs:", n_MSV87961, "\n",
  "Shared DETs:", n_shared_MSV87961, "\n",
  "Primary overlap:",
  round(overlap_main_MSV87961 * 100, 2), "%\n",
  "Validation overlap:",
  round(overlap_val_MSV87961 * 100, 2), "%\n",
  "Concordance:",
  round(concordance_MSV87961 * 100, 2), "%\n"
)

cat(
  "\nMSV095985:\n",
  "Primary DETs:", n_main, "\n",
  "Validation DETs:", n_PXD056356, "\n",
  "Shared DETs:", n_shared_PXD056356, "\n",
  "Primary overlap:",
  round(overlap_main_PXD056356 * 100, 2), "%\n",
  "Validation overlap:",
  round(overlap_val_PXD056356 * 100, 2), "%\n",
  "Concordance:",
  round(concordance_PXD056356 * 100, 2), "%\n"
)

# Data frame for plotting
plot_df <-
  tibble::tibble(
    
    dataset = c(
      "MSV087961",
      "MSV087961",
      "MSV087961",
      "MSV095985",
      "MSV095985",
      "MSV095985"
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
      overlap_main_MSV87961,
      overlap_val_MSV87961,
      concordance_MSV87961,
      overlap_main_PXD056356,
      overlap_val_PXD056356,
      concordance_PXD056356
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
    
    # Convert to percentage
    percentage = proportion * 100,
    
    # Exact percentage label
    label = paste0(
      formatC(
        percentage,
        format = "f",
        digits = 2
      ),
      "%"
    )
  )


# Display plotting dataframe
plot_df

# Create grouped bar plot
p <-
  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = dataset,
      y = proportion,
      fill = metric
    )
  ) +
  
  # Add grouped bars
  ggplot2::geom_col(
    position = ggplot2::position_dodge(
      width = 0.65
    ),
    width = 0.5,
    color = "black",
    linewidth = 0.3
  ) +
  
  # Exact percentage labels
  ggplot2::geom_text(
    ggplot2::aes(
      label = label
    ),
    position = ggplot2::position_dodge(
      width = 0.65
    ),
    vjust = -0.4,
    size = 3
  ) +
  
  # Set y-axis from 0 to 110%
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      1.10
    ),
    labels = scales::percent_format(
      accuracy = 1
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +
  
  # Define colors
  ggplot2::scale_fill_manual(
    values = c(
      "Primary overlap" = "#46351D",
      "Validation overlap" = "#8EA4D2",
      "Concordance" = "#F4F1BB"
    )
  ) +
  
  # Define axis labels and legend
  ggplot2::labs(
    x = NULL,
    y = "Percentage",
    fill = NULL
  ) +
  
  # Apply classic theme
  ggplot2::theme_classic(
    base_size = 12
  ) +
  
  # Position legend and format x-axis
  ggplot2::theme(
    legend.position = "right",
    axis.text.x = ggplot2::element_text(
      face = "bold"
    )
  )

# Display plot
p

# Save plot
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/valid_bars_prot.pdf",
  plot = p,
  width = 5,
  height = 2.7
)
