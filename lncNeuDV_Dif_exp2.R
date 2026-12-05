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


# 1. Upload data ---------------------------------------------------------------
# Reading RDS
se <- readRDS("/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/SE_full.rds")

# Vector w/ the SE objects names
#se_objects <- c("se_HS401", "se_HS975", "se_HS980", "se_HS983a",
#                "se_WA09.LT2e", "se_WA14")


# 2. Subsetting per time pair --------------------------------------------------
se$condition

# Recode condition
se$condition <- recode(se$condition,
                       "Population of mixed neurons" = "D37",
                       "Neuronal induction D9" = "D09",
                       "Neuronal induction D4" = "D04",
                       "hESC" = "D0")

# Helper function to subset by condition pair
subset_se <- function(se, cond1, cond2) {
  selected <- se[, se$condition %in% c(cond1, cond2)]
  selected$condition <- droplevels(factor(selected$condition, levels = c(cond1, cond2)))
  return(selected)
}

# Generate the 5 SE objects
se_D0_D37 <- subset_se(se, "D0", "D37")
se_D0_D09 <- subset_se(se, "D0", "D09")
se_D0_D04 <- subset_se(se, "D0", "D04")
se_D09_D37 <- subset_se(se, "D09", "D37")
se_D04_D09 <- subset_se(se, "D04", "D09")

# Define output path
output_path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/"

# Save the objects
saveRDS(se_D0_D37, file = file.path(output_path, "se_D0_D37.rds"))
saveRDS(se_D0_D09, file = file.path(output_path, "se_D0_D09.rds"))
saveRDS(se_D0_D04, file = file.path(output_path, "se_D0_D04.rds"))
saveRDS(se_D09_D37, file = file.path(output_path, "se_D09_D37.rds"))
saveRDS(se_D04_D09, file = file.path(output_path, "se_D04_D09.rds"))


# 3. Adjusting metadata table --------------------------------------------------
# Reading samples metadata
GSE249035_meta <- read_csv("/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv")

# Adjusting timepoints
GSE249035_meta$cell_type <- recode(GSE249035_meta$cell_type, 
                                   "Population of mixed neurons" = "D37",
                                   "Neuronal induction D9" = "D09",
                                   "Neuronal induction D4" = "D04",
                                   "hESC" = "D0")

# Listing cell lines
table(GSE249035_meta$cell_line)

# Creating genotype column
GSE249035_meta$genotype <- NA

# Including genotype information
GSE249035_meta$genotype[GSE249035_meta$cell_line == "WA14"] <- "XY"
GSE249035_meta$genotype[GSE249035_meta$cell_line == "WA09-LT2e"] <- "XX"
GSE249035_meta$genotype[GSE249035_meta$cell_line == "HS975"] <- "XX"
GSE249035_meta$genotype[GSE249035_meta$cell_line == "HS980"] <- "XX"
GSE249035_meta$genotype[GSE249035_meta$cell_line == "HS983a"] <- "XY"
GSE249035_meta$genotype[GSE249035_meta$cell_line == "HS401"] <- "XY"

# Summarizing metadata table
colnames(GSE249035_meta)

GSE249035_meta_sum <- GSE249035_meta[, (names(GSE249035_meta) %in% 
                                          c("Run", "cell_line", "cell_type", "genotype"))]

names(GSE249035_meta_sum)[names(GSE249035_meta_sum) == "Run"] <- "sample"
names(GSE249035_meta_sum)[names(GSE249035_meta_sum) == "cell_type"] <- "Condition"


# 4. Fishpond for DET analysis -------------------------------------------------
# Vetor com os nomes dos objetos SE para os pares (atenção: esses objetos já devem estar carregados!)
se_pairs <- c("se_D0_D37", "se_D0_D09", "se_D0_D04",
              "se_D09_D37", "se_D04_D09")

# Caminho para a pasta onde os arquivos .rds estão localizados
path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/"

# Loop para ler, recodificar a condição e salvar no ambiente global
for (obj_name in se_pairs) {
  file_path <- file.path(path, paste0(obj_name, ".rds"))
  obj <- readRDS(file_path)
  
  # Salva com o nome original no ambiente
  assign(obj_name, obj)
}

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Saving path
save_dir <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/Temp_only/"

# Processing SE objects loop
for (se_name in se_pairs) {
  message("Processando: ", se_name)
  
  # Getting the object
  y <- get(se_name)
  
  # Extracting condition column levels
  conds <- sort(unique(as.character(y$condition)))
  
  # Determining levels to compare (first: control; second: treatment)
  # Essa ordem dita qual comparação será feita no swish (controle x tratado)
  y$condition <- factor(y$condition, levels = conds)
  
  # Squash Technical Reps (collapsing)
  y <- fishpond::scaleInfReps(y)
  
  # Filter rows
  y <- fishpond::labelKeep(y, minCount = 10, minN = 3)
  y <- y[mcols(y)$keep, ]
  
  # Differential expression
  y <- fishpond::swish(y, x = "condition", cov = "cell_line")
  
  # Collecting DE analysis results as a dataframe
  DET_results <- S4Vectors::mcols(y) %>%
    as.data.frame() %>%
    rownames_to_column("transcript_id") %>%
    as_tibble()
  
  # Merging reference/dictionary information about DETs
  DET_results_dic <- DET_results %>%
    left_join(txtogene_vh48, by = "transcript_id") %>%
    dplyr::select(1,5,8,9,11,15,16,18)       # Filtering the dataframe
  
  # Filtering DETs
#  DET_results_dic_filt <- DET_results_dic %>%
#    filter(abs(log2FC) > 1 & pvalue < 0.05)
  
  # Adjusting file name
  out_name <- paste0("DET_", gsub("__+", "_", gsub("[^[:alnum:]_]", "_", se_name)), ".csv")
  out_path <- file.path(save_dir, out_name)
  
  # Saving results
  write.csv(DET_results_dic, out_path, row.names = FALSE)
}
