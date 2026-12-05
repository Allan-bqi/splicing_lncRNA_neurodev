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


# 1. Upload data ---------------------------------------------------------------
# Uploading DET df
DET_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Filtering
DET_filtered <- DET_full %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(!comparison %in% c("D09_D37", "D04_D09"))

# TPM table
TPM_full <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv")

# Adjusting
TPM_full <- column_to_rownames(TPM_full, "...1")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Removing cols
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 7)

# Merging
DET_filtered <- dplyr::left_join(
  DET_filtered,
  txtogene_small,
  by = "transcript_name"
)

# # Uploading TxDb
# TxDbv48 <- txdbmaker::makeTxDbFromGFF(
#   "/home/allanca/data-raw/gencode.v48.annotation.gtf.gz",
#   format = "gtf"
# )
#
# # Extract exons grouped by transcript
# exons_by_tx <- exonsBy(
#   TxDbv48,
#   by = "tx",
#   use.names = TRUE
# )
# 
# # Count number of exons per transcript
# exon_counts <- tibble(
#   transcript_id = names(exons_by_tx),
#   n_exons = as.integer(lengths(exons_by_tx))
# )
# 
# # Merging
# DET_filtered <- DET_filtered %>%
#   left_join(
#     exon_counts,
#     by = "transcript_id"
#   )


# 2. Spliting by regulation ----------------------------------------------------
# Isolating lncRNAs
df_filtered_lnc <- DET_filtered %>%
  dplyr::filter(transcript_type %in% c("lncRNA"))

# Separar o dataframe principal em uma lista de dataframes por comparação
lncRNA_split_by_comparison <- split(df_filtered_lnc, df_filtered_lnc$comparison)

# Criar listas separadas para up e down regulados
lncRNA_up_list <- list()
lncRNA_down_list <- list()

# Loop sobre cada comparação para gerar os subconjuntos
for (comp_name in names(lncRNA_split_by_comparison)) {
  df_comp <- lncRNA_split_by_comparison[[comp_name]]
  
  # Subset para upregulados (log2FC > 0)
  lncRNA_up_list[[comp_name]] <- df_comp %>% dplyr::filter(log2FC > 0)
  
  # Subset para downregulados (log2FC < 0)
  lncRNA_down_list[[comp_name]] <- df_comp %>% dplyr::filter(log2FC < 0)
}

# Extrair vetores únicos de gene_name para upregulados
lncRNA_up_genes <- lapply(lncRNA_up_list, function(df) unique(df$gene_name))

# Extrair vetores únicos de gene_name para downregulados
lncRNA_down_genes <- lapply(lncRNA_down_list, function(df) unique(df$gene_name))


# 3. Comparison with Venn Diagram ----------------------------------------------
# Loop para cada comparação
for (comp_name in names(lncRNA_up_genes)) {
  
  # Criar uma lista com os vetores up e down da comparação atual
  gene_sets <- list(
    Up = lncRNA_up_genes[[comp_name]],
    Down = lncRNA_down_genes[[comp_name]]
  )
  
  # Gerar o Venn diagram com ggVennDiagram
  venn_plot <- ggVennDiagram(
    gene_sets,
    label_alpha = 0.5,
    #    set_color = c("Up" = "#d73027", "Down" = "#4575b4"),
    set_size = NA
  ) +
    ggtitle(paste("lncRNA genes -", comp_name)) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5))
  
  # Mostrar o plot
  print(venn_plot)
  
  # Se quiser salvar:
  ggsave(paste0("/home/allanca/neurodev_proj/images/venn_", comp_name, ".pdf"), 
         plot = venn_plot, width = 2.2, height = 3)
}


# 4. Retrieving overlaps -------------------------------------------------------
# Criar uma lista para armazenar os genes comuns entre up e down por comparação
lncRNA_common_genes <- list()

# Loop sobre as comparações
for (comp_name in names(lncRNA_up_genes)) {
  # Verifica se a comparação também existe na lista de downregulados
  if (comp_name %in% names(lncRNA_down_genes)) {
    # Intersecção dos nomes de genes
    common_genes <- intersect(lncRNA_up_genes[[comp_name]], lncRNA_down_genes[[comp_name]])
    
    # Armazenar na lista
    lncRNA_common_genes[[comp_name]] <- common_genes
  }
}

# Visualizar os resultados
lncRNA_common_genes

# Transformar a lista em um data frame para facilitar visualização
lncRNA_common_df <- data.frame(
  comparison = rep(names(lncRNA_common_genes), sapply(lncRNA_common_genes, length)),
  gene_name = unlist(lncRNA_common_genes)
)

# Ver
print(lncRNA_common_df)

# Saving
write.csv(lncRNA_common_df, "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/overlap_up_down.csv", 
          row.names = FALSE)


# 5. TPM line plot -------------------------------------------------------------
# Storing
Overlap <- lncRNA_common_df

# Filtering overlap
overlap_filtered <- Overlap %>%
  dplyr::filter(comparison == "D0_D37")

# Collect unique gene names from Overlap as a vector
overlap_genes <- unique(overlap_filtered$gene_name)

# # (OPTIONAL) Filter by specific genes
# overlap_genes <- dplyr::intersect(
#   overlap_genes,
#   c("ENTPD1-AS1", "LINC00467", "LINC01198", "MAILR", "RRP7BP")
# )

# Filter DET_filtered using those gene names
DET_filtered_overlap <- DET_filtered %>%
  dplyr::filter(gene_name %in% overlap_genes) %>%
  dplyr::filter(comparison == "D0_D37")

# Extract unique transcript names from DET_filtered_overlap
overlap_transcripts <- unique(DET_filtered_overlap$transcript_name)

# Filter TPM_full by rownames
TPM_full_overlap <- TPM_full[rownames(TPM_full) %in% overlap_transcripts, , drop = FALSE]

# Convert TPM matrix to dataframe and keep transcript_name
TPM_df <- TPM_full_overlap %>%
  base::as.data.frame() %>%
  tibble::rownames_to_column(var = "transcript_name")

# Pivot to long format
TPM_long <- TPM_df %>%
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "sample",
    values_to = "TPM"
  )

# Extract stage from sample name (before first "_")
TPM_long <- TPM_long %>%
  dplyr::mutate(
    stage = stringr::str_extract(sample, "^[^_]+")
  )

# Add gene_name from DET_filtered_overlap
TPM_long <- TPM_long %>%
  dplyr::left_join(
    DET_filtered_overlap %>%
      dplyr::select(transcript_name, gene_name),
    by = "transcript_name"
  )

# Log-transform TPM at the sample level
TPM_long <- TPM_long %>%
  dplyr::mutate(
    log_TPM_plus1 = base::log2(TPM + 1)
  )

# Summarise mean log2(TPM + 1) and 95% CI per transcript and stage
TPM_summary <- TPM_long %>%
  dplyr::group_by(transcript_name, gene_name, stage) %>%
  dplyr::summarise(
    mean_log_TPM_plus1 = base::mean(log_TPM_plus1, na.rm = TRUE),
    sd_log_TPM         = stats::sd(log_TPM_plus1, na.rm = TRUE),
    n                  = dplyr::n(),
    se_log_TPM         = sd_log_TPM / base::sqrt(n),
    CI_lower           = mean_log_TPM_plus1 - 1.96 * se_log_TPM,
    CI_upper           = mean_log_TPM_plus1 + 1.96 * se_log_TPM,
    .groups = "drop"
  )

# Collect log2FC per transcript
log2FC_df <- DET_filtered_overlap %>%
  dplyr::select(transcript_name, log2FC) %>%
  dplyr::distinct()

# Merge with TPM_summary
TPM_summary <- TPM_summary %>%
  dplyr::left_join(
    log2FC_df,
    by = "transcript_name"
  )

# Create Expression column
TPM_summary <- TPM_summary %>%
  dplyr::mutate(
    Expression = dplyr::case_when(
      log2FC > 0 ~ "Increase",
      log2FC < 0 ~ "Decrease",
      TRUE       ~ NA_character_
    )
  )

# Control gene order
TPM_summary$gene_name <- factor(
  TPM_summary$gene_name,
  levels = c("MAILR", "RRP7BP", "ENTPD1-AS1", "LINC00467", "LINC01198")
)

# Plotting
p1 <- ggplot2::ggplot(
  TPM_summary,
  ggplot2::aes(
    x = stage,
    y = mean_log_TPM_plus1,
    group = transcript_name,
    color = Expression,
    fill  = Expression
  )
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = CI_lower, ymax = CI_upper),
    alpha = 0.25,
    color = NA
  ) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::facet_wrap(
    ~ gene_name,
    scales = "free_y",
    nrow = 1
  ) +
  ggplot2::scale_color_manual(
    values = c(
      "Increase" = "#d73027",
      "Decrease" = "#4575b4"
    )
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "Increase" = "#d73027",
      "Decrease" = "#4575b4"
    )
  ) +
  ggplot2::labs(
    x = "Differentiation day",
    y = "log2(TPM + 1) ± IC95%"
  ) +
  ggplot2::theme_classic()

# Saving
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/Iso_shift_TPM_line.pdf",
  plot = p1,
  width = 11,
  height = 2
)


# 6. Violin plots --------------------------------------------------------------
# Filtering overlap
overlap_filtered <- Overlap %>%
  dplyr::filter(comparison == "D0_D37")

# Collect unique gene names from Overlap as a vector
overlap_genes <- unique(overlap_filtered$gene_name)

# (OPTIONAL) Filter by specific genes
overlap_genes <- dplyr::intersect(
  overlap_genes,
  c("MAILR", "RRP7BP", "ENTPD1-AS1", "LINC00467", "LINC01198")
)

# Filter DET_filtered using those gene names
DET_filtered_overlap <- DET_filtered %>%
  dplyr::filter(gene_name %in% overlap_genes) %>%
  dplyr::filter(comparison == "D0_D37")

# Extract unique transcript names from DET_filtered_overlap
overlap_transcripts <- unique(DET_filtered_overlap$transcript_name)

# Filter TPM_full by rownames
TPM_full_overlap <- TPM_full[rownames(TPM_full) %in% overlap_transcripts, , drop = FALSE]

# Convert TPM matrix to dataframe and keep transcript_name
TPM_df <- TPM_full_overlap %>%
  base::as.data.frame() %>%
  tibble::rownames_to_column(var = "transcript_name")

# Pivot to long format
TPM_long <- TPM_df %>%
  tidyr::pivot_longer(
    cols = -transcript_name,
    names_to = "sample",
    values_to = "TPM"
  )

# Extract stage from sample name (before first "_")
TPM_long <- TPM_long %>%
  dplyr::mutate(
    stage = stringr::str_extract(sample, "^[^_]+")
  )

# Add gene_name from DET_filtered_overlap
TPM_long <- TPM_long %>%
  dplyr::left_join(
    DET_filtered_overlap %>%
      dplyr::select(transcript_name, gene_name),
    by = "transcript_name"
  )

# Filter only stages D0 and D37
TPM_long_D0_D37 <- TPM_long %>%
  dplyr::filter(stage %in% c("D0", "D37"))

# Control stage order
TPM_long_D0_D37$stage <- factor(
  TPM_long_D0_D37$stage,
  levels = c("D0", "D37")
)

# Control gene order
TPM_long_D0_D37$gene_name <- factor(
  TPM_long_D0_D37$gene_name,
  levels = c("MAILR", "RRP7BP", "ENTPD1-AS1", "LINC00467", "LINC01198")
)

# Plotting
p2 <- ggplot2::ggplot(
  TPM_long_D0_D37,
  ggplot2::aes(
    x = transcript_name,
    y = TPM,
    fill = stage
  )
) +
  ggplot2::geom_violin(
    trim = T,
    alpha = 0.5,
    width = 1,
    position = ggplot2::position_dodge(width = 0.9)
  ) +
  ggplot2::geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.7,
    color = "black",
    position = ggplot2::position_dodge(width = 0.9)
  ) +
  ggplot2::geom_point(
    ggplot2::aes(color = stage),
    position = ggplot2::position_jitterdodge(
      jitter.width = 0.08,
      dodge.width  = 0.9
    ),
    size = 1.6,
    alpha = 0.5
  ) +
  ggh4x::facet_grid2(
    . ~ gene_name,
    scales = "free",
    space  = "free_x",
    independent = "y"
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "D0" = "#92C8C6",
      "D37" = "#172127"
    )
  ) +
  ggplot2::scale_color_manual(
    values = c(
      "D0" = "#92C8C6",
      "D37" = "#172127"
    )
  ) +
  ggplot2::labs(
    x = "Transcript",
    y = "TPM",
    fill = "Stage",
    color = "Stage"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    panel.grid.major.x = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      size = 12,
      face = "bold"
    ),
    panel.spacing.x = grid::unit(1.2, "lines")
  )

# Saving
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/Iso_shift_boxplot.pdf",
  plot = p2,
  width = 14,
  height = 3
)