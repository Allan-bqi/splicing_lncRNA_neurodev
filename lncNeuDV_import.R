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


# 1. Using TXIMPORT ------------------------------------------------------------
# Downloading reference transcriptome from GENCODE (Not necessary if you already have it uploaded)
#download_reference(version = "48", file_type = "fasta")
#download_reference(version = "48", file_type = "gtf")

# Accessing the fasta path with the annotation
fasta_path <- "data-raw/gencode.v48.transcripts.fa.gz"
read_lines(fasta_path, n_max = 5)

# Reading the library index
GSE249035_index <- read_delim("/home/allanca/neurodev_proj/rawdata/GSE249035/index.txt", 
                              "\t", escape_double = FALSE, col_names = FALSE, 
                              trim_ws = TRUE)

files <- file.path("/home/allanca/salmon_quant/GSE249035",
                   paste0(GSE249035_index$X1, "_quant"), "quant.sf")


# 2. Tximeta to import ---------------------------------------------------------------
# Treating file paths as a dataframe
files_df <- as.data.frame(files)
files_df <- rownames_to_column(files_df)

# Reading metadata
GSE249035_meta <- read_csv("/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv")

# Filtering metadata
GSE249035_meta <- GSE249035_meta %>%
  dplyr::select(1,8,9,31)

# Rownames to column
GSE249035_meta <- rownames_to_column(GSE249035_meta)

# Adjusting metadata 1
GSE249035_meta <- GSE249035_meta %>%
  mutate(
    cell_type = case_when(
      cell_type == "hESC" ~ "D0",
      cell_type == "Neuronal induction D4" ~ "D04",
      cell_type == "Neuronal induction D9" ~ "D09",
      cell_type == "Population of mixed neurons" ~ "D37",
      TRUE                          ~ cell_type
    )
  )

# Adjusting metadata 2
GSE249035_meta <- GSE249035_meta %>%
  mutate(
    sex = case_when(
      sex == "male" ~ "XY",
      sex == "female" ~ "XX",
      TRUE                          ~ sex
    )
  ) %>%
  dplyr::rename(genotype = sex)

# Associating file path with metadata
files_df_joined <- files_df %>%
  left_join(GSE249035_meta, by = "rowname") %>%
  dplyr::mutate(timediff_genotype = paste(cell_type, genotype, sep = "_"))

# Adjusting col names ("names" and "files" are needy)
files_df_joined <- files_df_joined %>%
  group_by(timediff_genotype) %>%
  mutate(names = paste0(timediff_genotype, "_", row_number())) %>%
  ungroup()

# Running tximeta
se <- tximeta(files_df_joined)

# Summarizing to gene
se_gene <- summarizeToGene(se)


# 3. Exploring and saving ------------------------------------------------------
# Exploring a SE (SummarizedExperiment) object
class(se)
dim(se)                   # Number of features (genes/transcripts) x samples
assay(se, "counts")       # Counts
assay(se, "abundance")    # Normalized counts (TPM)

rowData(se)               # metadados das features (genes, transcritos)
head(rowData(se))
rownames(se)              # nomes das features (transcript IDs ou gene IDs)

colData(se)               # metadados das amostras
head(colData(se))
colnames(se)              # nomes das colunas (amostras)

# Transforming the conditions on factors
se$cell_type <- factor(se$cell_type,
                       levels = c("D0", 
                                  "D04",
                                  "D09",
                                  "D37"))

se$cell_line <- factor(se$cell_line,
                       levels = c("HS980",
                                  "HS983a",
                                  "WA09-LT2e",
                                  "WA14",
                                  "HS401",
                                  "HS975"))

se$genotype <- factor(se$genotype,
                     levels = c("XX",
                                "XY"))

# Saving the whole SummerizedExperiment object
saveRDS(se, file = "/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_tx_full.rds")


# 4. Gene level ----------------------------------------------------------------
# Summarizing to gene
se_gene <- summarizeToGene(se)

# Exploring
se_gene$cell_type
se_gene$genotype

# Saving the SummerizedExperiment object at gene-level
saveRDS(se_gene, file = "/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_gene_full.rds")
