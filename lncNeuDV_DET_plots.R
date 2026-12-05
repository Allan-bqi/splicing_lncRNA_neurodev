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


# 1. Upload data ---------------------------------------------------------------
# Uploading
full_df <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv")

# Assigning regulation
filtered_df <- full_df %>%
  mutate(direction = if_else( log2FC > 0, "Up", "Down")) 

# (Optional) Removing subsequent phases comparison
filtered_df <- filtered_df %>%
  dplyr::filter(!comparison %in% c("D0_D37", "D0_D09")) %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::filter(abs(log2FC) > 2)

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Summerizing reference table
tx2gene_small <- txtogene_vh48 %>%
  dplyr::select(transcript_name, transcript_type) %>%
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


# 2. Integrated DET visualization ----------------------------------------------
# Set paths
data_path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035"
image_path <- "/home/allanca/neurodev_proj/images"

# Set thresholds
tpm_cutoff <- 1
q_cutoff <- 0.05
lfc_cutoff <- 2

# Define timepoints
time_levels <- c("D0", "D04", "D09", "D37")

# Define comparisons for the complete dataset
comparison_levels <- c(
  "D0_D04",
  "D04_D09",
  "D09_D37",
  "D0_D37"
)

# Define comparisons for DET panels B-D
comparison_levels_BCD <- c(
  "D0_D04",
  "D0_D09",
  "D0_D37"
)

# Define transcript biotypes
type_levels <- c(
  "protein_coding",
  "lncRNA",
  "retained_intron"
)

# Define biotype labels
type_labels <- c(
  "protein_coding" = "Protein-coding",
  "lncRNA" = "lncRNA",
  "retained_intron" = "Retained intron"
)

# Define biotype colors
type_cols <- c(
  "protein_coding" = "#04F06A",
  "lncRNA" = "#41521F",
  "retained_intron" = "#F3E5CE"
)

# Define regulation colors
direction_cols <- c(
  "Up" = "#C94C4C",
  "Down" = "#3478A8",
  "Not significant" = "#D5D9DC"
)

# Define developmental timepoint colors
day_cols <- c(
  "D0" = "#B7D9D5",
  "D04" = "#80B7B3",
  "D09" = "#4E8589",
  "D37" = "#244C5A"
)

# Load the differential transcript expression table if it is not already in the environment
if (!exists("full_df")) {
  full_df <- readr::read_csv(
    file.path(data_path, "DET_tables", "DET_full_df.csv"),
    show_col_types = FALSE
  )
}

# Load the normalized transcript abundance matrix if it is not already in the environment
if (!exists("TPM_full")) {
  TPM_full <- readr::read_csv(
    file.path(data_path, "tx_norm_counts.csv"),
    show_col_types = FALSE
  ) |>
    tibble::column_to_rownames("...1")
}

# Load transcript annotations if they are not already in the environment
if (!exists("tx2gene_small")) {
  tx2gene_small <- isoformic::make_tx_to_gene(
    file_path = "data-raw/gencode.v48.transcripts.fa.gz",
    file_type = "fasta"
  ) |>
    dplyr::select(
      transcript_name,
      transcript_type
    ) |>
    dplyr::distinct(
      transcript_name,
      .keep_all = TRUE
    )
}

# Attach transcript annotations when they are not already present
if (!"transcript_type" %in% names(full_df)) {
  full_df <- full_df |>
    dplyr::left_join(
      tx2gene_small,
      by = "transcript_name"
    )
}

# Define significant DETs across all transcript biotypes for the selected comparisons
all_det_df <- full_df |>
  dplyr::filter(
    comparison %in% comparison_levels_BCD,
    !is.na(qvalue),
    qvalue < q_cutoff,
    !is.na(log2FC),
    abs(log2FC) > lfc_cutoff
  ) |>
  dplyr::mutate(
    comparison = factor(
      comparison,
      levels = comparison_levels_BCD
    )
  )

# Define significant DETs for the three biotypes shown in panels B-D
det_df <- all_det_df |>
  dplyr::filter(
    transcript_type %in% type_levels
  ) |>
  dplyr::mutate(
    transcript_type = factor(
      transcript_type,
      levels = type_levels
    ),
    direction = dplyr::if_else(
      log2FC > lfc_cutoff,
      "Up",
      "Down"
    )
  )

# Prepare all transcript-level results for panel C, retaining nonsignificant transcripts
scatter_df <- full_df |>
  dplyr::filter(
    comparison %in% comparison_levels_BCD,
    transcript_type %in% type_levels,
    !is.na(log2FC)
  ) |>
  dplyr::mutate(
    comparison = factor(
      comparison,
      levels = comparison_levels_BCD
    ),
    transcript_type = factor(
      transcript_type,
      levels = type_levels
    ),
    direction = dplyr::case_when(
      !is.na(qvalue) &
        qvalue < q_cutoff &
        log2FC > lfc_cutoff ~ "Up",
      !is.na(qvalue) &
        qvalue < q_cutoff &
        log2FC < -lfc_cutoff ~ "Down",
      TRUE ~ "Not significant"
    )
  )

# Count expressed transcripts by sample and biotype
tx_keep <- tx2gene_small |>
  dplyr::filter(
    transcript_type %in% c("protein_coding", "lncRNA"),
    transcript_name %in% rownames(TPM_full)
  )

# Calculate the number of expressed transcripts for each sample
exp_df <- purrr::map_dfr(
  c("protein_coding", "lncRNA"),
  function(tp) {
    tx_subset <- tx_keep |>
      dplyr::filter(
        transcript_type == tp
      )
    
    tpm_subset <- TPM_full[
      tx_subset$transcript_name,
      ,
      drop = FALSE
    ]
    
    n_exp <- colSums(
      tpm_subset > tpm_cutoff,
      na.rm = TRUE
    )
    
    tibble::tibble(
      sample = names(n_exp),
      expressed_transcripts = as.numeric(n_exp),
      transcript_type = tp
    )
  }
) |>
  dplyr::mutate(
    timepoint = sub("_.*", "", sample),
    timepoint = factor(
      timepoint,
      levels = time_levels
    ),
    transcript_type = factor(
      transcript_type,
      levels = c("protein_coding", "lncRNA"),
      labels = c("Protein-coding", "lncRNA")
    )
  )

# Define adjacent developmental comparisons for panel A
expression_comparisons <- list(
  c("D0", "D04"),
  c("D04", "D09"),
  c("D09", "D37")
)

# Plot A: distributions of expressed transcripts
pA <- ggplot2::ggplot(
  exp_df,
  ggplot2::aes(
    x = timepoint,
    y = expressed_transcripts,
    fill = timepoint
  )
) +
  ggplot2::geom_violin(
    trim = FALSE,
    scale = "width",
    alpha = 0.8,
    colour = NA
  ) +
  ggplot2::geom_boxplot(
    width = 0.13,
    outlier.shape = NA,
    fill = "white",
    colour = "#333333",
    linewidth = 0.35
  ) +
  ggrastr::geom_point_rast(
    position = ggplot2::position_jitter(
      width = 0.09,
      height = 0
    ),
    size = 1.4,
    alpha = 0.55,
    raster.dpi = 300
  ) +
  ggplot2::stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 2.5,
    fill = "white",
    colour = "#202020"
  ) +
  # Use the asymptotic Wilcoxon test when tied values are present
  ggpubr::stat_compare_means(
    comparisons = expression_comparisons,
    method = "wilcox.test",
    method.args = list(exact = FALSE),
    p.adjust.method = "BH",
    label = "p.signif",
    hide.ns = TRUE,
    size = 3,
    tip.length = 0.01
  ) +
  ggplot2::facet_wrap(
    ~ transcript_type,
    nrow = 1,
    scales = "free_y"
  ) +
  ggplot2::scale_fill_manual(
    values = day_cols
  ) +
  ggplot2::scale_x_discrete(
    drop = FALSE
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Expressed transcripts (TPM > 1)"
  ) +
  ggplot2::theme_classic(
    base_size = 10
  ) +
  ggplot2::theme(
    legend.position = "none",
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      colour = "#222222"
    ),
    axis.text = ggplot2::element_text(
      colour = "#222222"
    ),
    axis.title.y = ggplot2::element_text(
      margin = ggplot2::margin(r = 7)
    ),
    plot.margin = ggplot2::margin(5, 8, 2, 5)
  )

# Calculate the total number of significant large-effect DETs across all biotypes for each comparison
all_det_totals <- all_det_df |>
  dplyr::count(
    comparison,
    name = "all_det_count"
  ) |>
  tidyr::complete(
    comparison = factor(
      comparison_levels_BCD,
      levels = comparison_levels_BCD
    ),
    fill = list(
      all_det_count = 0
    )
  )

# Count significant DETs by biotype and comparison
biotype_counts <- det_df |>
  dplyr::count(
    comparison,
    transcript_type,
    name = "n"
  )

# Calculate biotype proportions using all significant DETs as the denominator
biotype_df <- tidyr::expand_grid(
  comparison = factor(
    comparison_levels_BCD,
    levels = comparison_levels_BCD
  ),
  transcript_type = factor(
    type_levels,
    levels = type_levels
  )
) |>
  dplyr::left_join(
    biotype_counts,
    by = c("comparison", "transcript_type")
  ) |>
  dplyr::mutate(
    n = tidyr::replace_na(n, 0L)
  ) |>
  dplyr::left_join(
    all_det_totals,
    by = "comparison"
  ) |>
  dplyr::mutate(
    proportion = dplyr::if_else(
      all_det_count > 0,
      n / all_det_count,
      0
    )
  )

# Prepare labels and order for the developmental transitions
biotype_df <- biotype_df |>
  dplyr::mutate(
    comparison = factor(
      as.character(comparison),
      levels = rev(c("D0_D04", "D0_D09", "D0_D37")),
      labels = rev(c("D0–D04", "D0–D09", "D0–D37"))
    ),
    transcript_type = factor(
      as.character(transcript_type),
      levels = type_levels,
      labels = unname(type_labels[type_levels])
    )
  )

# Define vertical offsets to separate biotype lollipops within each transition
biotype_df <- biotype_df |>
  dplyr::mutate(
    y_position = as.numeric(comparison) +
      dplyr::case_when(
        transcript_type == "Protein-coding" ~ -0.22,
        transcript_type == "lncRNA" ~ 0,
        transcript_type == "Retained intron" ~ 0.22
      )
  )

# Define colors using the same labels as transcript_type in the plotting data
type_cols_labeled <- stats::setNames(
  unname(type_cols[type_levels]),
  unname(type_labels[type_levels])
)

# Plot B: horizontal lollipop plot of biotype fractions across transitions
pB <- ggplot2::ggplot(
  biotype_df,
  ggplot2::aes(
    x = proportion,
    y = y_position,
    colour = transcript_type
  )
) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = proportion,
      y = y_position,
      yend = y_position
    ),
    linewidth = 0.8,
    alpha = 0.8
  ) +
  ggplot2::geom_point(
    ggplot2::aes(size = n),
    alpha = 0.95
  ) +
  ggplot2::scale_colour_manual(
    values = type_cols_labeled,
    breaks = unname(type_labels[type_levels]),
    name = "Transcript type",
    drop = FALSE
  ) +
  ggplot2::scale_size_continuous(
    range = c(2, 4.5),
    name = "DET count"
  ) +
  ggplot2::scale_x_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    expand = ggplot2::expansion(mult = c(0, 0.02))
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq_along(rev(comparison_levels_BCD)),
    labels = rev(c("D0–D04", "D0–D09", "D0–D37")),
    limits = c(0.5, length(comparison_levels_BCD) + 0.5),
    expand = c(0, 0)
  ) +
  ggplot2::labs(
    x = "Fraction of all significant DETs",
    y = "Developmental transition"
  ) +
  ggplot2::theme_classic(
    base_size = 10
  ) +
  ggplot2::theme(
    legend.position = "bottom",
    legend.title = ggplot2::element_text(face = "bold"),
    axis.text = ggplot2::element_text(
      colour = "#222222"
    ),
    axis.title.x = ggplot2::element_text(
      margin = ggplot2::margin(t = 7)
    ),
    axis.title.y = ggplot2::element_text(
      margin = ggplot2::margin(r = 7)
    ),
    plot.margin = ggplot2::margin(4, 8, 2, 5)
  )

# Create horizontal positions for transcript biotype and comparison combinations
scatter_df <- scatter_df |>
  dplyr::mutate(
    type_index = match(as.character(transcript_type), type_levels),
    comparison_index = match(
      as.character(comparison),
      comparison_levels_BCD
    ),
    x_position = (
      (type_index - 1) * length(comparison_levels_BCD)
    ) + comparison_index
  )

# Define the y-axis limits for panel C
max_abs_lfc <- max(abs(scatter_df$log2FC), na.rm = TRUE)

# Ensure sufficient vertical space for the fold-change distribution
y_limit <- max(3, ceiling(max_abs_lfc))

# Define background rectangles for each transcript biotype
biotype_background <- data.frame(
  transcript_type = type_levels,
  xmin = (seq_along(type_levels) - 1) *
    length(comparison_levels_BCD) + 0.5,
  xmax = seq_along(type_levels) *
    length(comparison_levels_BCD) + 0.5,
  ymin = -y_limit,
  ymax = y_limit
) |>
  dplyr::mutate(
    bg_colour = unname(type_cols[transcript_type])
  )

# Define the comparison metadata strip positioned at y = 0
comparison_strip <- expand.grid(
  type_index = seq_along(type_levels),
  comparison_index = seq_along(comparison_levels_BCD)
) |>
  dplyr::mutate(
    x_position = (
      (type_index - 1) * length(comparison_levels_BCD)
    ) + comparison_index,
    strip_colour = dplyr::case_when(
      comparison_index == 1 ~ "#E4E9EC",
      comparison_index == 2 ~ "#B6C7CF",
      comparison_index == 3 ~ "#8099A5"
    ),
    comparison_label = comparison_levels_BCD[comparison_index]
  )

# Set the height of the comparison strip centered on y = 0
strip_half_height <- y_limit * 0.035

# Build panel C: transcript-level fold changes with biotype-colored backgrounds
pC <- ggplot2::ggplot() +
  ggplot2::geom_rect(
    data = biotype_background,
    ggplot2::aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = bg_colour
    ),
    alpha = 0.5,
    color = NA,
    inherit.aes = FALSE
  ) +
  ggplot2::geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.4
  ) +
  ggplot2::geom_hline(
    yintercept = c(-2, 2),
    color = "grey30",
    linewidth = 0.35,
    linetype = "dashed"
  ) +
  ggplot2::geom_rect(
    data = comparison_strip,
    ggplot2::aes(
      xmin = x_position - 0.5,
      xmax = x_position + 0.5,
      ymin = -strip_half_height,
      ymax = strip_half_height,
      fill = strip_colour
    ),
    color = "white",
    linewidth = 0.25,
    inherit.aes = FALSE
  ) +
  ggrastr::geom_point_rast(
    data = scatter_df,
    ggplot2::aes(
      x = x_position,
      y = log2FC,
      color = direction
    ),
    position = ggplot2::position_jitter(
      width = 0.28,
      height = 0
    ),
    size = 0.65,
    alpha = 0.75,
    raster.dpi = 600
  ) +
  ggplot2::scale_fill_identity() +
  ggplot2::scale_color_manual(
    values = direction_cols,
    breaks = c("Up", "Down", "Not significant"),
    labels = c("Upregulated", "Downregulated", "Not significant"),
    name = NULL
  ) +
  ggplot2::scale_x_continuous(
    breaks = NULL,
    limits = c(
      0.5,
      length(type_levels) * length(comparison_levels_BCD) + 0.5
    ),
    expand = c(0, 0)
  ) +
  ggplot2::scale_y_continuous(
    limits = c(-y_limit, y_limit),
    breaks = pretty(c(-y_limit, y_limit)),
    expand = c(0, 0)
  ) +
  ggplot2::labs(
    x = NULL,
    y = expression(log[2] * " fold change")
  ) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    legend.position = "top",
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank(),
    axis.title.x = ggplot2::element_blank(),
    axis.line.x = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(color = "black"),
    axis.title.y = ggplot2::element_text(color = "black")
  )

# Count up- and downregulated DETs for every biotype and comparison
count_df <- det_df |>
  dplyr::count(
    transcript_type,
    comparison,
    direction,
    name = "n"
  ) |>
  tidyr::complete(
    transcript_type = factor(
      type_levels,
      levels = type_levels
    ),
    comparison = factor(
      comparison_levels_BCD,
      levels = comparison_levels_BCD
    ),
    direction = factor(
      c("Up", "Down"),
      levels = c("Up", "Down")
    ),
    fill = list(
      n = 0
    )
  )

# Prepare bold numeric labels for panel D
count_labels <- count_df |>
  dplyr::mutate(
    direction = factor(
      direction,
      levels = c("Up", "Down")
    )
  )

# Plot D: counts of up- and downregulated DETs
pD <- ggplot2::ggplot(
  count_df,
  ggplot2::aes(
    x = comparison,
    y = n,
    colour = direction,
    group = direction
  )
) +
  ggplot2::geom_line(
    linewidth = 0.8,
    position = ggplot2::position_dodge(
      width = 0.08
    )
  ) +
  ggplot2::geom_point(
    size = 2.2,
    position = ggplot2::position_dodge(
      width = 0.08
    )
  ) +
  ggplot2::geom_text(
    data = count_labels,
    ggplot2::aes(
      label = n,
      group = direction
    ),
    position = ggplot2::position_dodge(
      width = 0.08
    ),
    vjust = -0.7,
    size = 2.5,
    fontface = "bold",
    show.legend = FALSE,
    check_overlap = TRUE
  ) +
  ggplot2::facet_wrap(
    ~ transcript_type,
    nrow = 1,
    scales = "free_y",
    labeller = ggplot2::as_labeller(type_labels)
  ) +
  ggplot2::scale_colour_manual(
    values = c(
      "Up" = direction_cols[["Up"]],
      "Down" = direction_cols[["Down"]]
    ),
    breaks = c("Up", "Down"),
    labels = c(
      "Upregulated",
      "Downregulated"
    ),
    name = NULL
  ) +
  ggplot2::scale_x_discrete(
    limits = comparison_levels_BCD,
    labels = c(
      "D0–D04",
      "D0–D09",
      "D0–D37"
    )
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0.02, 0.18)
    )
  ) +
  ggplot2::labs(
    x = "Developmental transition",
    y = "Significant DETs"
  ) +
  ggplot2::theme_classic(
    base_size = 10
  ) +
  ggplot2::theme(
    legend.position = "top",
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold",
      colour = "#222222"
    ),
    axis.text.x = ggplot2::element_text(
      angle = 0,
      hjust = 0.5,
      colour = "#222222"
    ),
    axis.text.y = ggplot2::element_text(
      colour = "#222222"
    ),
    plot.margin = ggplot2::margin(4, 8, 5, 5)
  )

# Assemble the integrated figure with taller upper panels
figure_DET <- patchwork::wrap_plots(
  A = pA,
  B = pB,
  C = pC,
  D = pD,
  design = "
AC
BD
",
  widths = c(1, 2),
  heights = c(1.7, 1),
  guides = "collect"
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  ) &
  ggplot2::theme(
    legend.position = "right",
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 12
    )
  )

# Render the complete figure
#figure_DET

# Save the integrated figure as a vector PDF with rasterized scatter points
ggplot2::ggsave(
  filename = file.path(
    image_path,
    "DET_integrated_figure.pdf"
  ),
  plot = figure_DET,
  width = 12,
  height = 5.3,
  units = "in",
  device = grDevices::cairo_pdf,
  dpi = 300,
  limitsize = FALSE
)


# 3. Enrichment per phase ------------------------------------------------------
# Set seed and parallel processing
set.seed(123)

# Registra a análise para usar 4 núcleos simultaneamente
BiocParallel::register(BiocParallel::MulticoreParam(workers = 4))

# Load the GO Biological Process gene sets
genesets_list <- fgsea::gmtPathways(
  gmt.file = "/home/allanca/turrini_data/enrich_database_human/c5.go.bp.v2026.1.Hs.symbols.gmt"
)

# Keep all DETs from the selected comparisons without prefiltering by log2FC, q-value, or transcript type
det_enrich_input <- full_df |>
  dplyr::filter(
    !comparison %in% c("D09_D37", "D04_D09")
  )

# Check that the required transcript-level information is available
required_cols <- c(
  "comparison",
  "transcript_name",
  "gene_name",
  "transcript_type",
  "log2FC"
)

if (!all(required_cols %in% names(det_enrich_input))) {
  stop(
    "Missing required columns: ",
    paste(
      setdiff(required_cols, names(det_enrich_input)),
      collapse = ", "
    )
  )
}

# Check for transcripts without matching GENCODE annotations
if (any(is.na(det_enrich_input$gene_name))) {
  warning(
    sum(is.na(det_enrich_input$gene_name)),
    " DET rows have no matching gene annotation and may not contribute to enrichment."
  )
}

# Initialize the enrichment results list
enrich_list <- list()

# Run enrichment separately for each developmental comparison
for (cmp in base::unique(det_enrich_input$comparison)) {
  
  # Subset all DETs belonging to the current comparison
  df_sub <- det_enrich_input |>
    dplyr::filter(
      comparison == cmp,
      !is.na(transcript_name),
      !is.na(gene_name),
      !is.na(transcript_type),
      !is.na(log2FC)
    )
  
  # Skip comparisons without usable transcripts
  if (base::nrow(df_sub) == 0) next
  
  # Run isoformic enrichment without prefiltering individual DETs
  enrich_df <- isoformic::run_enrichment(
    det_df = df_sub,
    genesets_list = genesets_list,
    tx_to_gene = txtogene_vh48,
    pval_cutoff = 0.05,
    lfc_cutoff = 2
  )
  
  # Skip comparisons without enrichment results
  if (base::nrow(enrich_df) == 0) next
  
  # Convert list columns to character columns for CSV export
  enrich_df[] <- lapply(enrich_df, function(x) {
    if (base::is.list(x)) {
      vapply(
        x,
        function(y) paste(y, collapse = ";"),
        character(1)
      )
    } else {
      x
    }
  })
  
  # Add the developmental comparison to the results
  enrich_df <- enrich_df |>
    dplyr::mutate(
      comparison = cmp
    )
  
  # Store the results for the current comparison
  enrich_list[[cmp]] <- enrich_df
}

# Combine enrichment results across comparisons
final_enrichment_df <- dplyr::bind_rows(enrich_list)

# Count enrichment results with unavailable P-values or NES
na_enrichment_summary <- final_enrichment_df |>
  dplyr::summarise(
    n_pathways = dplyr::n(),
    n_missing_pval = sum(is.na(pval)),
    n_missing_padj = sum(is.na(padj)),
    n_missing_NES = sum(is.na(NES)),
    n_missing_log2err = sum(is.na(log2err))
  )

# Inspect the summary
print(na_enrichment_summary)

# Retain significant pathways with an absolute NES greater than one
final_enrichment_df <- final_enrichment_df |>
  dplyr::filter(
    padj < 0.05,
    abs(NES) > 1
  )

# Clean the GO Biological Process pathway names
final_enrichment_df <- final_enrichment_df |>
  dplyr::mutate(
    path_clean = pathway |>
      stringr::str_remove("^GOBP_") |>
      stringr::str_replace_all("_", " ") |>
      stringr::str_to_lower()
  )

# Save the final enrichment results
utils::write.csv(
  final_enrichment_df,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/total_enrichment_GO_BP.csv",
  row.names = FALSE
)


# 4. Enrich plot ---------------------------------------------------------------
# Load the enrichment results
enrich_raw <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/total_enrichment_GO_BP.csv"
)

# Define the number of pathways selected per comparison
top_n <- 10

# Filter protein-coding results and select the 10 lowest adjusted p-values
enrich_top <- enrich_raw |>
  dplyr::filter(
    experiment == "protein_coding",
    !is.na(NES),
    is.finite(NES),
    !is.na(padj),
    is.finite(padj),
    !is.na(comparison),
    !is.na(path_clean),
    !is.na(size)
  ) |>
  dplyr::group_by(comparison) |>
  dplyr::arrange(
    padj,
    .by_group = TRUE
  ) |>
  dplyr::slice_head(n = top_n) |>
  dplyr::ungroup()

# Preserve the original comparison order
comparison_levels <- unique(as.character(enrich_raw$comparison))
comparison_levels <- comparison_levels[
  !is.na(comparison_levels) &
    comparison_levels %in% enrich_top$comparison
]

# Set the comparison factor levels
enrich_top <- enrich_top |>
  dplyr::mutate(
    comparison = factor(
      comparison,
      levels = comparison_levels
    )
  )

# Order pathways by their maximum absolute NES
pathway_order <- enrich_top |>
  dplyr::group_by(path_clean) |>
  dplyr::summarise(
    max_abs_NES = max(abs(NES), na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::arrange(max_abs_NES) |>
  dplyr::pull(path_clean)

# Apply pathway ordering
enrich_top <- enrich_top |>
  dplyr::mutate(
    path_clean = factor(
      path_clean,
      levels = pathway_order
    )
  )

# Calculate symmetric color limits for positive and negative NES
nes_limit <- max(abs(enrich_top$NES), na.rm = TRUE)

# Build the bubble plot
p_dumbbell <- ggplot2::ggplot(
  enrich_top,
  ggplot2::aes(
    x = comparison,
    y = path_clean
  )
) +
  # Plot enrichment results as sized, NES-colored circles
  ggplot2::geom_point(
    ggplot2::aes(
      size = size,
      fill = NES
    ),
    shape = 21,
    color = "white",
    stroke = 0.5
  ) +
  # Use a diverging gradient centered at zero
  ggplot2::scale_fill_gradient2(
    low = "#6624C0",
    mid = "white",
    high = "#58B580",
    midpoint = 0,
    limits = c(-nes_limit, nes_limit),
    name = "NES",
    guide = ggplot2::guide_colorbar(
      title.theme = ggplot2::element_text(face = "bold")
    )
  ) +
  # Scale circle sizes and explicitly show circles in the size legend
  ggplot2::scale_size_continuous(
    range = c(2.5, 6.5),
    name = "Transcript set size",
    guide = ggplot2::guide_legend(
      title.theme = ggplot2::element_text(face = "bold"),
      override.aes = list(
        shape = 21,
        fill = "grey65",
        color = "black",
        stroke = 0.5
      )
    )
  ) +
  # Configure axes
  ggplot2::labs(
    x = "Comparison",
    y = NULL
  ) +
  # Add a continuous panel border and dashed gridlines
  ggplot2::theme_bw(
    base_size = 12
  ) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    panel.grid.major = ggplot2::element_line(
      color = "grey80",
      linetype = "dashed",
      linewidth = 0.35
    ),
    panel.grid.minor = ggplot2::element_line(
      color = "grey90",
      linetype = "dashed",
      linewidth = 0.25
    ),
    axis.text.x = ggplot2::element_text(
      angle = 35,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = ggplot2::element_text(
      color = "black",
      size = 9
    ),
    axis.title.x = ggplot2::element_text(
      face = "bold"
    ),
    legend.position = "right"
  )

# Display the plot
print(p_dumbbell)

# Save as a vector PDF
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/enrich_BP_dumbbell.pdf",
  plot = p_dumbbell,
  width = 6,
  height = 5)


# 5. Upset temporal ------------------------------------------------------------
# Load DET table
df2 <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv"
)

# Remove broad comparisons
df2 <- df2 %>%
  dplyr::filter(
    !comparison %in% c("D0_D37", "D0_D09")
  )

# Keep only significant transcripts
df2 <- df2 %>%
  dplyr::filter(
    abs(log2FC) > 1,
    qvalue < 0.05
  )

# Define comparison sets using all significant lncRNAs
comparison_sets <- list(
  
  D0_D04 = df2 %>%
    dplyr::filter(
      transcript_type == "lncRNA",
      comparison == "D0_D04"
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    base::unique(),
  
  D04_D09 = df2 %>%
    dplyr::filter(
      transcript_type == "lncRNA",
      comparison == "D04_D09"
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    base::unique(),
  
  D09_D37 = df2 %>%
    dplyr::filter(
      transcript_type == "lncRNA",
      comparison == "D09_D37"
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    base::unique()
)

# Build reference combination matrix
ref_mat <- ComplexHeatmap::make_comb_mat(
  comparison_sets
)

# Extract combination names
comb_names <- ComplexHeatmap::comb_name(
  ref_mat
)

# Define function to compute stacked UP/DOWN counts
get_stacked_counts <- function(
    df_input
) {
  
  # Build UP sets
  up_sets <- list(
    
    D0_D04 = df_input %>%
      dplyr::filter(
        comparison == "D0_D04",
        log2FC > 0
      ) %>%
      dplyr::pull(
        transcript_name
      ) %>%
      base::unique(),
    
    D04_D09 = df_input %>%
      dplyr::filter(
        comparison == "D04_D09",
        log2FC > 0
      ) %>%
      dplyr::pull(
        transcript_name
      ) %>%
      base::unique(),
    
    D09_D37 = df_input %>%
      dplyr::filter(
        comparison == "D09_D37",
        log2FC > 0
      ) %>%
      dplyr::pull(
        transcript_name
      ) %>%
      base::unique()
  )
  
  # Build DOWN sets
  down_sets <- list(
    
    D0_D04 = df_input %>%
      dplyr::filter(
        comparison == "D0_D04",
        log2FC < 0
      ) %>%
      dplyr::pull(
        transcript_name
      ) %>%
      base::unique(),
    
    D04_D09 = df_input %>%
      dplyr::filter(
        comparison == "D04_D09",
        log2FC < 0
      ) %>%
      dplyr::pull(
        transcript_name
      ) %>%
      base::unique(),
    
    D09_D37 = df_input %>%
      dplyr::filter(
        comparison == "D09_D37",
        log2FC < 0
      ) %>%
      dplyr::pull(
        transcript_name
      ) %>%
      base::unique()
  )
  
  # Build UP combination matrix
  comb_up <- ComplexHeatmap::make_comb_mat(
    up_sets
  )
  
  # Build DOWN combination matrix
  comb_down <- ComplexHeatmap::make_comb_mat(
    down_sets
  )
  
  # Extract UP intersection sizes
  up_vec <- ComplexHeatmap::comb_size(
    comb_up
  )[comb_names]
  
  # Extract DOWN intersection sizes
  down_vec <- ComplexHeatmap::comb_size(
    comb_down
  )[comb_names]
  
  # Replace missing values
  up_vec[base::is.na(up_vec)] <- 0
  
  # Replace missing values
  down_vec[base::is.na(down_vec)] <- 0
  
  # Return stacked matrix
  base::cbind(
    UP = up_vec,
    DOWN = down_vec
  )
}

# Subset lncRNA transcripts
df_lnc <- df2 %>%
  dplyr::filter(
    transcript_type == "lncRNA"
  )

# Subset protein-coding transcripts
df_pc <- df2 %>%
  dplyr::filter(
    transcript_type == "protein_coding"
  )

# Compute stacked counts for lncRNAs
lnc_matrix <- get_stacked_counts(
  df_lnc
)

# Compute stacked counts for protein-coding transcripts
pc_matrix <- get_stacked_counts(
  df_pc
)

# Build top annotation
top_ha <- ComplexHeatmap::HeatmapAnnotation(
  
  # Add lncRNA stacked barplot
  lncRNA = ComplexHeatmap::anno_barplot(
    lnc_matrix,
    gp = grid::gpar(
      fill = c(
        "#d73027",
        "#4575b4"
      ),
      col = NA
    ),
    border = FALSE,
    bar_width = 0.8,
    beside = FALSE,
    height = grid::unit(
      2.5,
      "cm"
    )
  ),
  
  # Add protein-coding stacked barplot
  protein_coding = ComplexHeatmap::anno_barplot(
    pc_matrix,
    gp = grid::gpar(
      fill = c(
        "#d73027",
        "#4575b4"
      ),
      col = NA
    ),
    border = FALSE,
    bar_width = 0.8,
    beside = FALSE,
    height = grid::unit(
      2.5,
      "cm"
    )
  ),
  
  # Define gap between annotations
  gap = grid::unit(
    2,
    "mm"
  ),
  
  # Define annotation name side
  annotation_name_side = "left",
  
  # Keep annotation names horizontal
  annotation_name_rot = 0,
  
  # Define annotation text aesthetics
  annotation_name_gp = grid::gpar(
    fontsize = 10,
    fontface = "bold"
  )
)

# Build UpSet plot
upset_final <- ComplexHeatmap::UpSet(
  
  # Add reference matrix
  ref_mat,
  
  # Add top annotations
  top_annotation = top_ha,
  
  # Define intersection color
  comb_col = "black",
  
  # Remove title
  column_title = NULL,
  
  # Order intersections by size
  comb_order = base::order(
    ComplexHeatmap::comb_size(
      ref_mat
    ),
    decreasing = TRUE
  ),
  
  # Add left annotation
  left_annotation = ComplexHeatmap::upset_left_annotation(
    ref_mat,
    width = grid::unit(
      1.5,
      "cm"
    )
  )
)

# Save plot
grDevices::pdf(
  "/home/allanca/neurodev_proj/images/upset_phase_updown.pdf",
  width = 3.5,
  height = 3.5
)

# Draw UpSet plot
ComplexHeatmap::draw(
  upset_final
)

# Close PDF device
grDevices::dev.off()


# 6. Core overlap up/down stackbarplots ----------------------------------------
# Extract intersection names
intersection_names <- ComplexHeatmap::comb_name(
  ref_mat
)

# Count number of phases involved in each intersection
n_sets <- stringr::str_count(
  intersection_names,
  "1"
)

# Identify overlaps involving at least two phases
overlap_idx <- n_sets > 2

# Compute total overlapping lncRNAs
lnc_overlap <- colSums(
  lnc_matrix[overlap_idx, , drop = FALSE]
)

# Compute total overlapping protein-coding transcripts
pc_overlap <- colSums(
  pc_matrix[overlap_idx, , drop = FALSE]
)

# Create summary dataframe
zoom_df <- data.frame(
  
  transcript_type = c(
    "lncRNA",
    "protein_coding"
  ),
  
  UP = c(
    lnc_overlap["UP"],
    pc_overlap["UP"]
  ),
  
  DOWN = c(
    lnc_overlap["DOWN"],
    pc_overlap["DOWN"]
  )
)

# Convert to long format
zoom_df_long <- tidyr::pivot_longer(
  zoom_df,
  cols = c(
    UP,
    DOWN
  ),
  names_to = "Direction",
  values_to = "Count"
)

# Generate overlap summary plot
p_overlap <- ggplot2::ggplot(
  zoom_df_long,
  ggplot2::aes(
    x = transcript_type,
    y = Count,
    fill = Direction
  )
) +
  
  # Add stacked bars
  ggplot2::geom_col(
    width = 0.7
  ) +
  
  # Add labels inside bars
  ggplot2::geom_text(
    ggplot2::aes(
      label = Count
    ),
    position = ggplot2::position_stack(
      vjust = 0.5
    ),
    fontface = "bold",
    size = 4,
    colour = "white"
  ) +
  
  # Facet by transcript type
  ggplot2::facet_wrap(
    ~ transcript_type,
    nrow = 1,
    scales = "free"
  ) +
  
  # Define colors
  ggplot2::scale_fill_manual(
    values = c(
      UP = "#d73027",
      DOWN = "#4575b4"
    )
  ) +
  
  # Define labels
  ggplot2::labs(
    x = NULL,
    y = "Transcripts shared by 3 phases"
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Customize appearance
  ggplot2::theme(
    
    axis.title.y = ggplot2::element_text(
      size = 12,
      face = "bold"
    ),
    
    axis.text.x = ggplot2::element_blank(),
    
    axis.ticks.x = ggplot2::element_blank(),
    
    axis.text.y = ggplot2::element_text(
      size = 11,
      face = "bold"
    ),
    
    strip.text = ggplot2::element_text(
      size = 12,
      face = "bold"
    ),
    
    legend.title = ggplot2::element_blank(),
    
    legend.text = ggplot2::element_text(
      face = "bold"
    ),
    
    legend.position = "top"
  )

# Print plot
p_overlap

# Save overlap summary plot
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/upset_phase_zoom.pdf",
  plot = p_overlap,
  width = 2,
  height = 2.5
)


# 7. Recovering total overlap --------------------------------------------------
# Create UP sets
up_sets <- list(
  
  D0_D04 = df2 %>%
    dplyr::filter(
      comparison == "D0_D04",
      log2FC > 0
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    unique(),
  
  D04_D09 = df2 %>%
    dplyr::filter(
      comparison == "D04_D09",
      log2FC > 0
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    unique(),
  
  D09_D37 = df2 %>%
    dplyr::filter(
      comparison == "D09_D37",
      log2FC > 0
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    unique()
)

# Create DOWN sets
down_sets <- list(
  
  D0_D04 = df2 %>%
    dplyr::filter(
      comparison == "D0_D04",
      log2FC < 0
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    unique(),
  
  D04_D09 = df2 %>%
    dplyr::filter(
      comparison == "D04_D09",
      log2FC < 0
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    unique(),
  
  D09_D37 = df2 %>%
    dplyr::filter(
      comparison == "D09_D37",
      log2FC < 0
    ) %>%
    dplyr::pull(
      transcript_name
    ) %>%
    unique()
)

# Build combination matrices
comb_mat_up <- ComplexHeatmap::make_comb_mat(
  up_sets
)

comb_mat_down <- ComplexHeatmap::make_comb_mat(
  down_sets
)

# Extract transcripts UP in all three phases
total_over_up <- data.frame(
  
  transcript_name = ComplexHeatmap::extract_comb(
    comb_mat_up,
    "111"
  ),
  
  direction = "UP"
)

# Extract transcripts DOWN in all three phases
total_over_down <- data.frame(
  
  transcript_name = ComplexHeatmap::extract_comb(
    comb_mat_down,
    "111"
  ),
  
  direction = "DOWN"
)

# Combine tables
total_overlap_df <- dplyr::bind_rows(
  total_over_up,
  total_over_down
)

# Add transcript type
total_overlap_df <- total_overlap_df %>%
  dplyr::left_join(
    df2 %>%
      dplyr::select(
        transcript_name,
        transcript_type
      ) %>%
      dplyr::distinct(),
    by = "transcript_name"
  ) %>%
  dplyr::select(
    transcript_name,
    transcript_type,
    direction
  )

# Keep only lncRNA and protein-coding transcripts
total_overlap_df <- total_overlap_df %>%
  dplyr::filter(
    transcript_type %in% c(
      "lncRNA",
      "protein_coding"
    )
  )

# Inspect
head(total_overlap_df)

# Save overlap table
write.csv(
  total_overlap_df,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/overlap_tables/transcripts_shared_all_3_phases.csv",
  row.names = FALSE
)


# 8. Heatmap of lncRNA core ----------------------------------------------------
# Load DET table
df3 <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv"
)

# Remove broad comparisons
df3 <- df3 %>%
  dplyr::filter(
    !comparison %in% c("D09_D37", "D04_D09")
  )

# Keep only significant transcripts
df3 <- df3 %>%
  dplyr::filter(
    abs(log2FC) > 1,
    qvalue < 0.05
  )

# Filter overlap table for lncRNAs only
lnc_overlap_df <- total_overlap_df %>%
  dplyr::filter(
    transcript_type == "lncRNA"
  )

# Filter original DET dataframe
df_total_overlap <- df3 %>%
  dplyr::filter(
    transcript_name %in% lnc_overlap_df$transcript_name
  )

# Build wide table
df_wide <- df_total_overlap %>%
  dplyr::select(
    transcript_name,
    comparison,
    log2FC
  ) %>%
  tidyr::pivot_wider(
    names_from = comparison,
    values_from = log2FC
  )

# Create matrix
mat <- as.matrix(
  df_wide[, -1]
)

# Assign rownames
rownames(mat) <- df_wide$transcript_name

# Create color scale
col_fun <- circlize::colorRamp2(
  c(
    min(mat, na.rm = TRUE),
    0,
    max(mat, na.rm = TRUE)
  ),
  c(
    "#4575b4",
    "white",
    "#d73027"
  )
)

# Save heatmap
pdf(
  "/home/allanca/neurodev_proj/images/htmap_total_overlap_lncRNA.pdf",
  width = 5,
  height = 8
)

ComplexHeatmap::pheatmap(
  mat,
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  col = col_fun,
  border_color = "gray20",
  cellwidth = 15,
  cellheight = 15,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  name = "log2FC"
)

dev.off()


# 9. EdgeR vs total overlap ---------------------------------------------------
# Read edgeR df
edge_df <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_edgeR_full.csv"
  )

# Read total overlap
overlap_df <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/overlap_tables/transcripts_shared_all_3_phases.csv"
  )

# Read DET table
DET_df <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv"
  )

# Removing not significant and phases comparison from swish
DET_df_filt <- DET_df %>%
  dplyr::filter(comparison %in% c("D0_D37")) %>%
  dplyr::filter(qvalue < 0.05)

# Removing not significant from edgeR
edge_df_filt <- edge_df %>%
  dplyr::filter(FDR < 0.05)

# Join the three data frames by transcript name
plot_df <- overlap_df %>%
  dplyr::select(transcript_name) %>%
  dplyr::inner_join(
    DET_df_filt %>%
      dplyr::select(transcript_name, log2FC),
    by = "transcript_name"
  ) %>%
  dplyr::inner_join(
    edge_df_filt %>%
      dplyr::select(transcript_name, logFC_D37_vs_D0),
    by = "transcript_name"
  )

# Compute Pearson correlation
cor_test <- stats::cor.test(
  plot_df$log2FC,
  plot_df$logFC_D37_vs_D0,
  method = "pearson"
)

# Extract correlation coefficient
r_value <- unname(cor_test$estimate)

# Extract p-value
p_value <- cor_test$p.value

# Create annotation label
label_text <- paste0(
  "r = ", round(r_value, 3),
  "\np = ", format.pval(p_value, digits = 3, eps = 1e-300)
)

# Add transcript annotation
plot_df <- plot_df %>%
  dplyr::left_join(
    tx2gene_small,
    by = "transcript_name"
  )

# Color palette
cores <- c(
  "protein_coding" = "#04F06A",
  "lncRNA" = "#41521F")

# Make scatter plot
p <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x = log2FC,
    y = logFC_D37_vs_D0,
    colour = transcript_type
  )
) +
  
  # Scatter points
  ggplot2::geom_point(
    alpha = 0.7,
    size = 2
  ) +
  
  # Linear regression line
  ggplot2::geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "black",
    linewidth = 0.8
  ) +
  
  # Manual color palette
  ggplot2::scale_colour_manual(
    values = cores,
    name = "Transcript type"
  ) +
  
  # Correlation annotation
  ggplot2::annotate(
    "text",
    x = Inf,
    y = Inf,
    label = label_text,
    hjust = 1.05,
    vjust = 1.5,
    size = 5
  ) +
  
  # Axis labels
  ggplot2::labs(
    x = expression("Swish " * log[2] * "FC"),
    y = expression("edgeR " * log[2] * "FC")
  ) +
  
  # Publication theme
  ggplot2::theme_classic() +
  
  # Improve text appearance
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 12),
    legend.title = ggplot2::element_text(size = 12),
    legend.text = ggplot2::element_text(size = 11)
  )

# Display plot
p

# Saving
ggsave(
  filename = paste0("/home/allanca/neurodev_proj/images/DET_overlap_validation.pdf"),
  plot = p, width = 5, height = 2)

