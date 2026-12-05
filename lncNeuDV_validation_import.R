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


# 1. Uploading Salmon quant data -----------------------------------------------
# Downloading reference transcriptome from GENCODE (Not necessary if you already have it uploaded)
#download_reference(version = "48", file_type = "fasta")
#download_reference(version = "48", file_type = "gtf")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Accessing the fasta path with the annotation
fasta_path <- "data-raw/gencode.v48.transcripts.fa.gz"
read_lines(fasta_path, n_max = 5)

# Reading library indexes
#GSE217469
GSE217469_index <- read_delim("/data/mendel/allanca/neurodev_proj/GSE217469/rawdata/index.txt", 
                        "\t", escape_double = FALSE, col_names = FALSE, 
                        trim_ws = TRUE)

#GSE303838
GSE303838_index <- read_delim("/data/mendel/allanca/neurodev_proj/GSE303838/rawdata/index.txt", 
                        "\t", escape_double = FALSE, col_names = FALSE, 
                        trim_ws = TRUE)

# Uploading quant files
#GSE217469
GSE217469_files <- file.path("/data/mendel/allanca/neurodev_proj/GSE217469/salmon_quant", paste0(GSE217469_index$X1), "quant.sf")
GSE217469_files_df <- as.data.frame(GSE217469_files)
GSE217469_files_df <- rownames_to_column(GSE217469_files_df)

#GSE303838
GSE303838_files <- file.path("/data/mendel/allanca/neurodev_proj/GSE303838/salmon_quant", paste0(GSE303838_index$X1), "quant.sf")
GSE303838_files_df <- as.data.frame(GSE303838_files)
GSE303838_files_df <- rownames_to_column(GSE303838_files_df)


# 2. Merging metadata and quant files path -------------------------------------
# Reading metadatas
#GSE217469
GSE217469_meta <- read_csv("/data/mendel/allanca/neurodev_proj/GSE217469/GSE217469_metadata.csv")
GSE217469_meta <- rownames_to_column(GSE217469_meta)

#GSE303838
GSE303838_meta <- read_csv("/data/mendel/allanca/neurodev_proj/GSE303838/GSE303838_metadata.csv")
GSE303838_meta <- rownames_to_column(GSE303838_meta)

# Associating file path with metadata
#GSE217469
GSE217469_files_df_joined <- left_join(GSE217469_files_df, GSE217469_meta, by = "rowname")

#GSE303838
GSE303838_files_df_joined <- left_join(GSE303838_files_df, GSE303838_meta, by = "rowname")


# 3. Tximeta to import ---------------------------------------------------------
# Adjusting col names (files and names are needy!) and filtering
#GSE217469
GSE217469_files_df_joined <- GSE217469_files_df_joined %>%
  group_by(time, cell_line) %>%
  mutate(
    names = paste(time, cell_line, row_number(), sep = "_")
  ) %>%
  ungroup()
names(GSE217469_files_df_joined)[names(GSE217469_files_df_joined) == "GSE217469_files"] <- "files"

#GSE303838
GSE303838_files_df_joined <- GSE303838_files_df_joined %>%
  group_by(time, cell_line) %>%
  mutate(
    names = paste(time, cell_line, row_number(), sep = "_")
  ) %>%
  ungroup()
names(GSE303838_files_df_joined)[names(GSE303838_files_df_joined) == "GSE303838_files"] <- "files"

# Running tximeta
GSE217469_se_tx <- tximeta(GSE217469_files_df_joined)
GSE303838_se_tx <- tximeta(GSE303838_files_df_joined)

# Transforming the conditions on factors
GSE217469_se_tx$time <- factor(GSE217469_se_tx$time, levels = c("D0", "D06", "D21"))
GSE303838_se_tx$time <- factor(GSE303838_se_tx$time, levels = c("D0", "D03", "D07", "D21"))


# 4. Scale and filter ----------------------------------------------------------
# Inspect
GSE217469_se_tx$time
GSE303838_se_tx$time

# # Scale inferential replicates
# GSE217469_se_tx <- fishpond::scaleInfReps(GSE217469_se_tx)
# GSE303838_se_tx <- fishpond::scaleInfReps(GSE303838_se_tx)

# Filter low counts
GSE217469_se_tx <- fishpond::labelKeep(GSE217469_se_tx, minCount = 10, minN = 3)
GSE217469_se_tx <- GSE217469_se_tx[mcols(GSE217469_se_tx)$keep,]

GSE303838_se_tx <- fishpond::labelKeep(GSE303838_se_tx, minCount = 10, minN = 3)
GSE303838_se_tx <- GSE303838_se_tx[mcols(GSE303838_se_tx)$keep,]

# Saving the whole SummerizedExperiment object
saveRDS(GSE217469_se_tx, file = "/data/mendel/allanca/neurodev_proj/GSE217469/GSE217469_se_tx.rds")
saveRDS(GSE303838_se_tx, file = "/data/mendel/allanca/neurodev_proj/GSE303838/GSE303838_se_tx.rds")


# 5. Collect TPM and counts ----------------------------------------------------
# Extract transcript TPMs from the SummarizedExperiment
GSE217469_TPM <- SummarizedExperiment::assay(GSE217469_se_tx, "abundance")
GSE303838_TPM <- SummarizedExperiment::assay(GSE303838_se_tx, "abundance")

# Extract transcript counts from the SummarizedExperiment
GSE217469_counts <- SummarizedExperiment::assay(GSE217469_se_tx, "counts")
GSE303838_counts <- SummarizedExperiment::assay(GSE303838_se_tx, "counts")

# Convert to dataframe
GSE217469_TPM_df <- as.data.frame(GSE217469_TPM)
GSE303838_TPM_df <- as.data.frame(GSE303838_TPM)
GSE217469_counts_df <- as.data.frame(GSE217469_counts)
GSE303838_counts_df <- as.data.frame(GSE303838_counts)

# Add transcript IDs as first column
GSE217469_TPM_df <- GSE217469_TPM_df %>% tibble::rownames_to_column("transcript_id")
GSE303838_TPM_df <- GSE303838_TPM_df %>% tibble::rownames_to_column("transcript_id")
GSE217469_counts_df <- GSE217469_counts_df %>% tibble::rownames_to_column("transcript_id")
GSE303838_counts_df <- GSE303838_counts_df %>% tibble::rownames_to_column("transcript_id")

# Adjusting dictionary
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(1,5) 

# Join dataframes with annotation
GSE217469_TPM_df <- GSE217469_TPM_df %>% dplyr::left_join(txtogene_small, by = "transcript_id")
GSE303838_TPM_df <- GSE303838_TPM_df %>% dplyr::left_join(txtogene_small, by = "transcript_id")
GSE217469_counts_df <- GSE217469_counts_df %>% dplyr::left_join(txtogene_small, by = "transcript_id")
GSE303838_counts_df <- GSE303838_counts_df %>% dplyr::left_join(txtogene_small, by = "transcript_id")

# Adjusting GSE217469_TPM_df
GSE217469_TPM_df <- GSE217469_TPM_df %>%
  dplyr::select(-transcript_id) %>%
  tibble::column_to_rownames("transcript_name")

# Adjusting GSE303838_TPM_df
GSE303838_TPM_df <- GSE303838_TPM_df %>%
  dplyr::select(-transcript_id) %>%
  tibble::column_to_rownames("transcript_name")

# Adjusting GSE217469_counts_df
GSE217469_counts_df <- GSE217469_counts_df %>%
  dplyr::select(-transcript_id) %>%
  tibble::column_to_rownames("transcript_name")

# Adjusting GSE303838_counts_df
GSE303838_counts_df <- GSE303838_counts_df %>%
  dplyr::select(-transcript_id) %>%
  tibble::column_to_rownames("transcript_name")

# Inspect
head(GSE217469_TPM_df)
head(GSE303838_TPM_df)
head(GSE217469_counts_df)
head(GSE303838_counts_df)

# Save
write.csv(GSE217469_TPM_df, "/data/mendel/allanca/neurodev_proj/GSE217469/TPM_full.csv", row.names = T)
write.csv(GSE303838_TPM_df, "/data/mendel/allanca/neurodev_proj/GSE303838/TPM_full.csv", row.names = T)
write.csv(GSE217469_counts_df, "/data/mendel/allanca/neurodev_proj/GSE217469/counts_full.csv", row.names = T)
write.csv(GSE303838_counts_df, "/data/mendel/allanca/neurodev_proj/GSE303838/counts_full.csv", row.names = T)


