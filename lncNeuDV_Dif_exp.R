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


# 2. Collecting normalized data ------------------------------------------------
# Working w/ a mirror
y <- se

# Squash Technical Reps (collapsed)
y <- fishpond::scaleInfReps(y)

# Filtering rows
y <- fishpond::labelKeep(y, minCount = 10, minN = 3)
y <- y[mcols(y)$keep,]

# Accessing normalized counts with replicates collapsed
norm_counts <- assay(y, "abundance")


# 3. Adjusting transcripts names -----------------------------------------------
# Adjusting reference table
txtogene_vh48 <- isoformic::make_tx_to_gene(file_path = "data-raw/gencode.v48.transcripts.fa.gz",
                                            file_type = "fasta")

# Summerizing reference table (Necessary for gene leve analysis)
tx2gene_small <- txtogene_vh48 %>% dplyr::select(transcript_id, transcript_name)

# Transfering rownames to column
norm_counts <- as.data.frame(norm_counts)
norm_counts <- rownames_to_column(norm_counts)

# Indexing transcript name to norm 
norm_counts_named <- left_join(norm_counts, tx2gene_small, 
                               by = c("rowname"="transcript_id"))

# Recoding rownames
rownames(norm_counts_named) <- norm_counts_named$transcript_name

# Deleting other columns
norm_counts_named <- norm_counts_named[, !(names(norm_counts_named) %in% 
                                             c("transcript_name", "rowname"))]


# 4. Adjusting metadata table --------------------------------------------------
# Transposing count df
#norm_counts_t <- t(norm_counts_named)

# Transforming in df
#norm_counts_t <- as.data.frame(norm_counts_t)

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

# Adjusting
GSE249035_meta <- GSE249035_meta %>%
  dplyr::mutate(timediff_genotype = paste(cell_type, genotype, sep = "_"))

# Adjusting /2
GSE249035_meta <- GSE249035_meta %>%
  group_by(timediff_genotype) %>%
  mutate(names = paste0(timediff_genotype, "_", row_number())) %>%
  ungroup()

# Saving
write.csv(GSE249035_meta, "/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv", 
          row.names = FALSE)

# Summarizing metadata table
colnames(GSE249035_meta)

GSE249035_meta_sum <- GSE249035_meta[, (names(GSE249035_meta) %in% 
                                          c("names", "cell_line", "cell_type", "genotype"))]

names(GSE249035_meta_sum)[names(GSE249035_meta_sum) == "names"] <- "sample"
names(GSE249035_meta_sum)[names(GSE249035_meta_sum) == "cell_type"] <- "Condition"


# 5. Whole data PCA ------------------------------------------------------------
# Reading TPM dataframe
norm_counts_named <- read.csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Setting rownames
rownames(norm_counts_named) <- norm_counts_named$X
norm_counts_named$X <- NULL

# Transposing normalized counts dataframe
expr_t <- t(norm_counts_named)

# Principal componente analysis
pca_res <- prcomp(expr_t, scale. = TRUE)

# Collecting PC scores
pca_df <- as.data.frame(pca_res$x)

# Sample column to be joined
pca_df$sample <- rownames(pca_df)

# Including metadata to samples
meta_df <- GSE249035_meta_sum
pca_df <- left_join(pca_df, meta_df, by = "sample")

# Plotting with ggplot2
PCA1 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition, shape = cell_line)) +
  geom_point(size = 4, alpha = 0.8) +
  labs(title = "PCA by condition",
       x = paste0("PC1 (", round(100 * summary(pca_res)$importance[2, 1], 1), "%)"),
       y = paste0("PC2 (", round(100 * summary(pca_res)$importance[2, 2], 1), "%)")) +
  scale_color_manual(values = c("D0" = "#92C8C6", "D04" = "#66808F", "D09" = "#354E5A", "D37" = "#172127")) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )


PCA2 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = genotype, shape = cell_line)) +
  geom_point(size = 4, alpha = 0.8) +
  labs(title = "PCA by genotype",
       x = paste0("PC1 (", round(100 * summary(pca_res)$importance[2, 1], 1), "%)"),
       y = paste0("PC2 (", round(100 * summary(pca_res)$importance[2, 2], 1), "%)")) +
  scale_color_manual(values = c("XX" = "#00C49A", "XY" = "#FFAC81")) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

# Panel with both plots (DEPOIS)
#plot_grid(PCA2, PCA1, labels = c("A", "B"), ncol = 2)
#facet_wrap(PCA2, PCA1)

# Saving plots
ggsave("/home/allanca/neurodev_proj/images/PCA1_by_condition.pdf", 
       plot = PCA1, width = 5, height = 3.5, dpi = 300)

ggsave("/home/allanca/neurodev_proj/images/PCA2_by_genotype.pdf", 
       plot = PCA2, width = 5, height = 3.5, dpi = 300)


# 6. Time-specific PCA ---------------------------------------------------------
# Verificar as categorias existentes
unique(GSE249035_meta_sum$Condition)

# Lista para guardar os plots
pca_plots <- list()

# Loop por cada categoria de Condition
for (cond in unique(GSE249035_meta_sum$Condition)) {
  
  # Filtrar metadado para a condição atual
  meta_sub <- GSE249035_meta_sum %>% filter(Condition == cond)
  
  # Pegar os nomes das amostras dessa condição
  samples_sub <- meta_sub$sample
  
  # Subsetar a matriz de contagens para essas amostras
  norm_sub <- norm_counts_named[, colnames(norm_counts_named) %in% samples_sub]
  
  # Verificar se os dados são numéricos
  norm_sub_mat <- norm_sub %>%
    mutate(across(everything(), as.numeric)) %>%
    as.matrix()
  
  # Transpor para amostras como linhas
  expr_t <- t(norm_sub_mat)
  
  # Remove genes com variância zero
  expr_t <- expr_t[, apply(expr_t, 2, function(x) var(x) != 0)]
  
  # Rodar PCA
  pca_res <- prcomp(expr_t, scale. = TRUE)
  pca_df <- as.data.frame(pca_res$x)
  pca_df$sample <- rownames(pca_df)
  
  # Juntar com metadados
  pca_df <- left_join(pca_df, meta_sub, by = "sample")
  
  # Gerar o gráfico
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = genotype, shape = cell_line)) +
    geom_point(size = 4, alpha = 0.8) +
    labs(title = paste("PCA - Condition:", cond),
         x = paste0("PC1 (", round(100 * summary(pca_res)$importance[2, 1], 1), "%)"),
         y = paste0("PC2 (", round(100 * summary(pca_res)$importance[2, 2], 1), "%)")) +
    scale_color_manual(values = c("XX" = "#00C49A", "XY" = "#FFAC81")) +
    theme_bw() +
    theme(
      text = element_text(size = 14),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  # Salvar na lista
  pca_plots[[cond]] <- p
  
  # Salvar individualmente em PDF
  ggsave(
    filename = paste0("/home/allanca/neurodev_proj/images/PCA_", cond, ".pdf"),
    plot = p, width = 5, height = 3.5)
}

pca_plots[["D0"]]
pca_plots[["D04"]]
pca_plots[["D09"]]
pca_plots[["D37"]]


# 7. Subsetted SE objects ------------------------------------------------------
# Vector w/ the SE objects names
se_objects <- c("se_HS401", "se_HS975", "se_HS980", "se_HS983a",
                "se_WA09_LT2e", "se_WA14")

# Caminho para a pasta onde os arquivos .rds estão localizados
path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/sum_objects/"

# Loop para ler, recodificar a condição e salvar no ambiente global
for (obj_name in se_objects) {
  file_path <- file.path(path, paste0(obj_name, ".rds"))
  obj <- readRDS(file_path)
  
  # Recodifica a coluna condition
  obj$condition <- recode(obj$condition,
                          "Population of mixed neurons" = "D37",
                          "Neuronal induction D9" = "D09",
                          "Neuronal induction D4" = "D04",
                          "hESC" = "D0")
  
  # Salva com o nome original no ambiente
  assign(obj_name, obj)
}

# Loop para gerar os três pares desejados por objeto SE
for (obj_name in se_objects) {
  
  # Obter objeto
  se_obj <- get(obj_name)
  
  # Substituir pontos por underscores para nomes válidos
  safe_name <- gsub("[^[:alnum:]_]", "_", obj_name)
  
  # hESC vs D4
  se_pair1 <- se_obj[, se_obj$condition %in% c("D0", "D04")]
  assign(paste0(safe_name, "_D0_D04"), se_pair1)
  
  # D4 vs D9
  se_pair2 <- se_obj[, se_obj$condition %in% c("D04", "D09")]
  assign(paste0(safe_name, "_D04_D09"), se_pair2)
  
  # D9 vs MN (Population of mixed neurons)
  se_pair3 <- se_obj[, se_obj$condition %in% c("D09", "D37")]
  assign(paste0(safe_name, "_D09_D37"), se_pair3)
}


# 8. Fishpond for DET analysis -------------------------------------------------
# Vetor com os nomes dos objetos SE para os pares (atenção: esses objetos já devem estar carregados!)
se_pairs <- c("se_HS401_D0_D04", "se_HS401_D04_D09", "se_HS401_D09_D37",
              "se_HS975_D0_D04", "se_HS975_D04_D09", "se_HS975_D09_D37",
              "se_HS980_D0_D04", "se_HS980_D04_D09", "se_HS980_D09_D37",
              "se_HS983a_D0_D04", "se_HS983a_D04_D09", "se_HS983a_D09_D37",
              "se_WA09_LT2e_D0_D04", "se_WA09_LT2e_D04_D09", "se_WA09_LT2e_D09_D37",
              "se_WA14_D0_D04", "se_WA14_D04_D09", "se_WA14_D09_D37")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Saving path
save_dir <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/"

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
  y <- fishpond::swish(y, x = "condition")
  
  # Collecting DE analysis results as a dataframe
  DET_results <- S4Vectors::mcols(y) %>%
    as.data.frame() %>%
    rownames_to_column("transcript_id") %>%
    as_tibble()
  
  # Merging reference/dictionary information about DETs
  DET_results_dic <- DET_results %>%
    left_join(txtogene_vh48, by = "transcript_id") %>%
    dplyr::select(1,8,9,11,15,16,18)       # Filtering the dataframe
  
  # Filtering DETs
  DET_results_dic_filt <- DET_results_dic %>%
    filter(abs(log2FC) > 1 & pvalue < 0.05)
  
  # Adjusting file name
  out_name <- paste0("DET_", gsub("__+", "_", gsub("[^[:alnum:]_]", "_", se_name)), ".csv")
  out_path <- file.path(save_dir, out_name)
  
  # Saving results
  write.csv(DET_results_dic_filt, out_path, row.names = FALSE)
}


# (COOL) Visualization -------------------------------------------------------------
# some grpahs to make it pretty
DET_results_dic_filt %>%
  ggplot() +
  geom_bar(aes(x = transcript_type, fill = transcript_type)) +
  theme_bw() +
  coord_flip()

DET_lncrnaonly <- DET_results_dic_filt %>% filter(transcript_type == "lncRNA")


# Plot
ggplot(DET_lncrnaonly, aes(x = transcript_type,y = transcript_name, fill = log2FC)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme_bw() +
  labs(title = "Fold change heatmap (lncRNAs)", x = "Comparison", y = "Gene") +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

cowplot::ggsave2("test_lncRNA_pdf.pdf", height = 50, width = 3, limitsize = FALSE)

# (BASE) DET analysis ----------------------------------------------------------
# Transferring SE
y <- se_HS401_D0_D04

# Determining levels to compare (first: control; second: treatment)
y$condition <- factor(y$condition,
                      levels = c("D0", "D04"))     # Essa ordem dita qual comparação será feita no swish (controle x tratado)

# Squash Technical Reps
y <- fishpond::scaleInfReps(y)

# Filter rows
y <- fishpond::labelKeep(y, minCount = 10, minN = 3)
y <- y[mcols(y)$keep,]

# Differential expression
y <- fishpond::swish(y, x = "condition")

# Collecting DE analysis results as a dataframe
DET_results <- S4Vectors::mcols(y) %>%
  base::as.data.frame()  %>%
  tibble::rownames_to_column("transcript_id")  %>%
  tibble::as_tibble()

# Merging reference information about DETs
DET_results_dic <- DET_results %>% left_join(txtogene_vh48, by = c("transcript_id"="transcript_id"))

# Filtering the dataframe
DET_results_dic <- DET_results_dic %>% dplyr::select(1,8,9,11,15,16,18)

# Filtering DETs
DET_results_dic_filt <- DET_results_dic %>% filter(abs(log2FC) > 1 & pvalue < 0.05)

# Saving the dataframe
write.csv(DET_results_dic_filt, "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_HS401_D0_D04.csv")


# (ALTERNATIVA) DESeq2 for DEG analysis ---------------------------------------------------
#run deseq2
ddsTxi <- DESeqDataSetFromTximport(tximporteddata_gene,                      # DESeq já pega da layer $counts do objeto tximport
                                   colData = GSE249035_index_exist,
                                   design = ~ X3)

res()

dds$Metformin

dds <- DESeq(ddsTxi)

resultsNames(dds)

test <- results(dds)

test <- as.data.frame(test)

# or to shrink log fold changes association with condition:
#10Mm Met
res_shr <- lfcShrink(dds, coef = "X3_metformin_vs_control", type="apeglm")