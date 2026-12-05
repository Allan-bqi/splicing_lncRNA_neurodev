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
# install.packages("ggnewscale")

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
library(limma)
library(purrr)


# 1. Upload data ---------------------------------------------------------------
# Define directory
psi_dir <- "/home/allanca/neurodev_proj/suppa2/psi"

# Store files
psi_files <- list.files(
  psi_dir,
  pattern = "\\.psi$",
  full.names = TRUE
)

# Read files
psi_list <- lapply(
  psi_files,
  read.delim,
  check.names = FALSE
)

# Set files' names
names(psi_list) <- gsub(
  ".psi",
  "",
  basename(psi_files)
)

# Check
head(psi_list$A3)

# Reading metadata
meta_df <- readr::read_csv("/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv") |>
  dplyr::select(Run, cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()


# 2. Tx to gene reference ------------------------------------------------------
# Reference transcriptome
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta"
)

# Removing cols
txtogene_biotype <- txtogene_vh48 %>%
  dplyr::select(2, 6, 8) %>%
  distinct()

# Remove duplicates while retaining gene_id
txtogene_biotype <- txtogene_biotype %>%
  dplyr::group_by(gene_id, gene_name) %>%
  dplyr::summarise(
    transcript_type = dplyr::case_when(
      any(transcript_type == "protein_coding") ~ "protein_coding",
      any(transcript_type == "lncRNA") ~ "lncRNA",
      TRUE ~ dplyr::first(transcript_type)
    ),
    .groups = "drop"
  )

# Checking
txtogene_biotype %>%
  dplyr::count(gene_name) %>%
  dplyr::filter(n > 1)

# Adjusting col name
txtogene_biotype <- txtogene_biotype %>% 
  dplyr::rename("gene_type" = "transcript_type")


# 3. Filtering events ----------------------------------------------------------
# Store event amount
before <- sapply(psi_list, nrow)

# Remove rows with all values missing (NA or NaN)
psi_list <- lapply(
  psi_list,
  function(df)
    df[
      rowSums(!is.na(df)) > 0,
      ,
      drop = FALSE
    ]
)

# Store event amount
after <- sapply(psi_list, nrow)

# Store data for tracking
data.frame(
  event = names(before),
  before = before,
  after = after,
  removed = before - after
)


# 4. Data preparation ----------------------------------------------------------
# Create an empty list to store PSI dataframes by stage
psi_stage_list <- list()

# Create an empty list to store event counts
event_count_list <- list()

# Loop over each SUPPA2 event type
for(event in names(psi_list)){
  
  # Extract PSI dataframe
  psi_df <- psi_list[[event]]
  
  # Convert row names into event_id
  psi_df <- psi_df %>%
    tibble::rownames_to_column("event_id")
  
  # Add gene and event annotations
  psi_df <- psi_df %>%
    dplyr::mutate(
      
      gene_id = stringr::str_extract(
        event_id,
        "^ENSG[^;]+"
      ),
      
      event_type = event
    )
  
  # Add gene annotation
  psi_df <- psi_df %>%
    dplyr::left_join(
      txtogene_biotype,
      by = "gene_id"
    )
  
  # Keep protein-coding genes and lncRNAs
  psi_df <- psi_df %>%
    dplyr::filter(
      gene_type %in% c(
        "protein_coding",
        "lncRNA"
      )
    )
  
  # Identify differentiation stages
  days <- unique(
    stringr::str_extract(
      colnames(psi_df),
      "^D[^_]+"
    )
  )
  
  # Remove non-sample columns
  days <- days[!is.na(days)]
  
  
  # Process each stage
  for(day in days){
    
    # Select sample columns belonging to this stage
    day_cols <- grep(
      paste0("^", day, "_"),
      colnames(psi_df),
      value = TRUE
    )
    
    
    # Select metadata + PSI columns
    day_df <- psi_df %>%
      dplyr::select(
        event_id,
        gene_id,
        gene_name,
        gene_type,
        event_type,
        dplyr::all_of(day_cols)
      )
    
    # Remove events where ALL samples are NA or NaN
    day_df <- day_df %>%
      dplyr::filter(
        rowSums(
          dplyr::across(
            dplyr::all_of(day_cols),
            ~ !is.na(.x) & !is.nan(.x)
          )
        ) > 0
      )
    
    # Store this event type within the corresponding stage
    if(is.null(psi_stage_list[[day]])){
      
      psi_stage_list[[day]] <- day_df
      
    } else {
      
      psi_stage_list[[day]] <- dplyr::bind_rows(
        psi_stage_list[[day]],
        day_df
      )
      
    }
    
    # Count remaining events by gene type
    day_counts <- day_df %>%
      dplyr::count(
        gene_type,
        name = "n_events"
      ) %>%
      dplyr::mutate(
        day = day,
        event = event
      )
    
    
    # Store counts
    event_count_list[[length(event_count_list) + 1]] <- day_counts
    
  }
  
}

# Combine event counts
event_count_summary <- dplyr::bind_rows(
  event_count_list
)

# Combine all stages into one dataframe
psi_all <- dplyr::bind_rows(
  psi_stage_list
)

# Convert to long format
psi_long <- psi_all %>%
  tidyr::pivot_longer(
    
    cols = dplyr::matches("^D[^_]+_"),
    
    names_to = "sample",
    
    values_to = "PSI"
    
  ) %>%
  dplyr::mutate(
    
    day = stringr::str_extract(
      sample,
      "^D[^_]+"
    )
    
  )

# Checks
dim(psi_all)
head(psi_all)
dim(psi_long)
head(psi_long)

# Filtering
psi_long_filt <- psi_long %>%
  dplyr::group_by(
    event_id,
    day
  ) %>%
  dplyr::filter(
    any(
      !is.na(PSI) &
        !is.nan(PSI)
    )
  ) %>%
  dplyr::ungroup()

# Check events
table(
  psi_long_filt$event_type,
  useNA = "ifany"
)

# Check biotype and stage
table(
  psi_long_filt$gene_type,
  psi_long_filt$day
)


# 5. Raw amount of events per gene ---------------------------------------------
# Number of AS events per gene
as_event_count <- psi_long_filt %>%
  
  # Count unique events per gene and stage
  dplyr::group_by(
    gene_id,
    gene_name,
    gene_type,
    day
  ) %>%
  
  dplyr::summarise(
    
    n_AS_events = dplyr::n_distinct(
      event_id
    ),
    
    .groups = "drop"
  )

# Summarize
as_event_count_summary <- as_event_count %>%
  
  dplyr::group_by(
    day,
    gene_type
  ) %>%
  
  dplyr::summarise(
    
    mean_n_AS_events = mean(
      n_AS_events,
      na.rm = TRUE
    ),
    
    median_n_AS_events = median(
      n_AS_events,
      na.rm = TRUE
    ),
    
    se_n_AS_events = stats::sd(
      n_AS_events,
      na.rm = TRUE
    ) / sqrt(
      dplyr::n()
    ),
    
    n_genes = dplyr::n(),
    
    .groups = "drop"
  )

# Define developmental stage order
as_event_count_summary$day <- factor(
  as_event_count_summary$day,
  levels = c(
    "D0",
    "D04",
    "D09",
    "D37"
  )
)

# Perform statistical tests for number of AS events
as_event_count_stats <- as_event_count %>%
  
  # Group by developmental stage
  dplyr::group_by(day) %>%
  
  # Compare gene types
  dplyr::summarise(
    
    # Extract p-value
    p_value = stats::wilcox.test(
      n_AS_events ~ gene_type
    )$p.value,
    
    # Define significance label
    label = dplyr::if_else(
      p_value < 0.05,
      "*",
      "ns"
    ),
    
    # Define y-axis position
    y_pos = max(
      n_AS_events,
      na.rm = TRUE
    ) * 0.017,
    
    .groups = "drop"
  )

# Define developmental stage order for statistics
as_event_count_stats$day <- factor(
  as_event_count_stats$day,
  levels = c(
    "D0",
    "D04",
    "D09",
    "D37"
  )
)

# Plot
p_as_event_count <- ggplot2::ggplot(
  as_event_count_summary,
  ggplot2::aes(
    x = day,
    y = mean_n_AS_events,
    color = gene_type,
    group = gene_type
  )
) +
  
  # Add line plot
  ggplot2::geom_line(
    linewidth = 1.2
  ) +
  
  # Add points
  ggplot2::geom_point(
    size = 3
  ) +
  
  # Add error bars
  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = mean_n_AS_events - se_n_AS_events,
      ymax = mean_n_AS_events + se_n_AS_events
    ),
    width = 0.15
  ) +
  
  # Add significance labels
  ggplot2::geom_text(
    data = as_event_count_stats,
    ggplot2::aes(
      x = day,
      y = y_pos,
      label = label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 5
  ) +
  
  # Define colors
  ggplot2::scale_color_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define labels
  ggplot2::labs(
    x = "Stage",
    y = expression(
      "# AS events" ~ "(mean" %+-% "SE)"
    )
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Remove legend
  ggplot2::theme(
    legend.position = "none"
  )

# Display plot
p_as_event_count

# Save
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/iso_switch_SUPPA_n.pdf",
  plot = p_as_event_count,
  width = 2,
  height = 2
)


# 6. AS event types per gene ---------------------------------------------------
# AS event-type diversity
as_event_type_diversity <- psi_long_filt %>%
  
  dplyr::group_by(
    gene_id,
    gene_name,
    gene_type,
    day
  ) %>%
  
  dplyr::summarise(
    
    n_AS_events = dplyr::n_distinct(
      event_id
    ),
    
    n_event_types = dplyr::n_distinct(
      event_type
    ),
    
    .groups = "drop"
  )  

# Summary
as_event_type_summary <- as_event_type_diversity %>%
  
  dplyr::group_by(
    day,
    gene_type
  ) %>%
  
  dplyr::summarise(
    
    mean_n_event_types = mean(
      n_event_types,
      na.rm = TRUE
    ),
    
    median_n_event_types = median(
      n_event_types,
      na.rm = TRUE
    ),
    
    se_n_event_types = stats::sd(
      n_event_types,
      na.rm = TRUE
    ) / sqrt(
      dplyr::n()
    ),
    
    .groups = "drop"
  )

# Define developmental stage order
as_event_type_summary$day <- factor(
  as_event_type_summary$day,
  levels = c(
    "D0",
    "D04",
    "D09",
    "D37"
  )
)

# Perform statistical tests for AS event-type diversity
as_event_type_stats <- as_event_type_diversity %>%
  
  # Group by developmental stage
  dplyr::group_by(day) %>%
  
  # Compare gene types
  dplyr::summarise(
    
    # Extract p-value
    p_value = stats::wilcox.test(
      n_event_types ~ gene_type
    )$p.value,
    
    # Define significance label
    label = dplyr::if_else(
      p_value < 0.05,
      "*",
      "ns"
    ),
    
    # Define y-axis position
    y_pos = max(
      n_event_types,
      na.rm = TRUE
    ) * 0.4,
    
    .groups = "drop"
  )

# Define developmental stage order for statistics
as_event_type_stats$day <- factor(
  as_event_type_stats$day,
  levels = c(
    "D0",
    "D04",
    "D09",
    "D37"
  )
)

# Plot
p_as_event_type_diversity <- ggplot2::ggplot(
  as_event_type_summary,
  ggplot2::aes(
    x = day,
    y = mean_n_event_types,
    color = gene_type,
    group = gene_type
  )
) +
  
  # Add line plot
  ggplot2::geom_line(
    linewidth = 1.2
  ) +
  
  # Add points
  ggplot2::geom_point(
    size = 3
  ) +
  
  # Add error bars
  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = mean_n_event_types - se_n_event_types,
      ymax = mean_n_event_types + se_n_event_types
    ),
    width = 0.15
  ) +
  
  # Add significance labels
  ggplot2::geom_text(
    data = as_event_type_stats,
    ggplot2::aes(
      x = day,
      y = y_pos,
      label = label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 5
  ) +
  
  # Define colors
  ggplot2::scale_color_manual(
    values = c(
      "lncRNA" = "#41521F",
      "protein_coding" = "#04F06A"
    )
  ) +
  
  # Define labels
  ggplot2::labs(
    x = "Stage",
    y = expression(
      "# AS types" ~
        "(mean" %+-% "SE)"
    )
  ) +
  
  # Apply theme
  ggplot2::theme_classic() +
  
  # Remove legend
  ggplot2::theme(
    legend.position = "none"
  )

# Display plot
p_as_event_type_diversity

# Save
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/iso_switch_SUPPA_types.pdf",
  plot = p_as_event_type_diversity,
  width = 2,
  height = 2
)


# 7. AS event to transcript assignment ----------------------------------------
# Define the directory containing the SUPPA2 .ioe files
ioe_dir <- "/home/allanca/neurodev_proj/suppa2/events"

# Define the alternative splicing event types
event_types <- c("A3", "A5", "AF", "AL", "MX", "RI", "SE")

# Construct the paths to the seven .ioe files
ioe_files <- file.path(
  ioe_dir,
  paste0("GSE249035_", event_types, "_strict.ioe")
)

# Check that all expected files exist
if (any(!file.exists(ioe_files))) {
  stop(
    "The following .ioe files were not found:\n",
    paste(ioe_files[!file.exists(ioe_files)], collapse = "\n")
  )
}

# Read each .ioe file and standardize its column names
ioe_list <- lapply(seq_along(ioe_files), function(i) {
  
  # Read the current SUPPA2 event file
  ioe <- read.delim(
    ioe_files[i],
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  # Standardize column names
  names(ioe) <- tolower(names(ioe))
  
  # Identify the column containing the PSI numerator transcripts
  numerator_col <- intersect(
    c("inclusion_transcripts", "alternative_transcripts"),
    names(ioe)
  )
  
  # Check that the required columns are present
  required_cols <- c("seqname", "gene_id", "event_id", "total_transcripts")
  
  if (!all(required_cols %in% names(ioe)) || length(numerator_col) != 1) {
    stop(
      "Unexpected column names in: ", basename(ioe_files[i]),
      "\nFound: ", paste(names(ioe), collapse = ", ")
    )
  }
  
  # Standardize the numerator transcript column name
  names(ioe)[names(ioe) == numerator_col] <- "psi_numerator_transcripts"
  
  # Add the event type from the filename
  ioe$event_type <- event_types[i]
  
  # Return the processed event table
  ioe
})

# Combine all seven event types
ioe_all <- dplyr::bind_rows(ioe_list)

# Expand the total transcript lists into one row per event-transcript association
total_map <- ioe_all |>
  dplyr::select(
    seqname,
    gene_id,
    event_id,
    event_type,
    total_transcripts
  ) |>
  tidyr::separate_longer_delim(
    total_transcripts,
    delim = ","
  ) |>
  dplyr::transmute(
    seqname,
    gene_id,
    event_id,
    event_type,
    transcript_id = trimws(total_transcripts),
    in_total_transcripts = TRUE
  ) |>
  dplyr::filter(
    !is.na(transcript_id),
    transcript_id != ""
  ) |>
  dplyr::distinct()

# Expand the PSI numerator transcript lists into one row per event-transcript association
numerator_map <- ioe_all |>
  dplyr::select(
    event_id,
    psi_numerator_transcripts
  ) |>
  tidyr::separate_longer_delim(
    psi_numerator_transcripts,
    delim = ","
  ) |>
  dplyr::transmute(
    event_id,
    transcript_id = trimws(psi_numerator_transcripts),
    in_psi_numerator = TRUE
  ) |>
  dplyr::filter(
    !is.na(transcript_id),
    transcript_id != ""
  ) |>
  dplyr::distinct()

# Build the event-transcript mapping and annotate PSI numerator membership
transcript_event_map <- total_map |>
  dplyr::left_join(
    numerator_map,
    by = c("event_id", "transcript_id")
  ) |>
  dplyr::mutate(
    in_psi_numerator = dplyr::coalesce(in_psi_numerator, FALSE),
    event_membership = dplyr::if_else(
      in_psi_numerator,
      "psi_numerator_transcript",
      "denominator_only_transcript"
    )
  ) |>
  dplyr::arrange(
    event_type,
    gene_id,
    event_id,
    transcript_id
  )

# Check whether any PSI numerator transcripts are absent from total_transcripts
numerator_not_in_total <- numerator_map |>
  dplyr::anti_join(
    total_map,
    by = c("event_id", "transcript_id")
  )

# Stop if the two transcript lists are inconsistent
if (nrow(numerator_not_in_total) > 0) {
  warning(
    nrow(numerator_not_in_total),
    " event-transcript pairs occur in the PSI numerator list but not in total_transcripts."
  )
}

# Inspect the event-transcript mapping
head(transcript_event_map)

# Summarize transcript associations by event type and PSI numerator membership
mapping_summary <- transcript_event_map |>
  dplyr::count(
    event_type,
    event_membership,
    name = "n_event_transcript_pairs"
  )

# Inspect the mapping summary
print(mapping_summary)

# Summerizing reference table
tx2gene_small_2 <- txtogene_vh48 %>%
  dplyr::select(transcript_id, transcript_name, transcript_type, gene_name) %>%
  dplyr::distinct()

# Remove columns 6 and 7 from transcript_event_map
transcript_event_map <- transcript_event_map |>
  dplyr::select(-c(6, 7))

# Join transcript_event_map with tx2gene_small_2 by transcript_id
transcript_event_map <- transcript_event_map |>
  dplyr::left_join(
    tx2gene_small_2,
    by = "transcript_id"
  )

# Remove denominator-only transcripts from transcript_event_map
transcript_event_map <- transcript_event_map |>
  dplyr::filter(event_membership != "denominator_only_transcript")

# Save the complete event-transcript mapping
write.csv(
  transcript_event_map,
  file.path("/home/allanca/neurodev_proj/suppa2/event_mapping.csv"),
  row.names = FALSE
)


# 8. Differential splicing test ------------------------------------------------
# Define the time-point order
time_levels <- c("D0", "D04", "D09", "D37")

# Prepare metadata and preserve the sample order
meta <- meta_df |>
  dplyr::mutate(
    cell_type = factor(cell_type, levels = time_levels),
    cell_line = factor(cell_line),
    names = as.character(names)
  ) |>
  dplyr::filter(!is.na(cell_type), !is.na(cell_line))

# Check that sample identifiers are unique
stopifnot(!anyDuplicated(meta$names))

# # Define the contrasts of interest
# contrast_matrix <- limma::makeContrasts(
#   D04_vs_D0 = cell_typeD04,
#   D09_vs_D04 = cell_typeD09 - cell_typeD04,
#   D37_vs_D09 = cell_typeD37 - cell_typeD09,
#   D09_vs_D0 = cell_typeD09,
#   D37_vs_D0 = cell_typeD37,
#   levels = stats::model.matrix(
#     ~ cell_type + cell_line,
#     data = meta
#   )
# )


# Define the differential-splicing analysis function
run_psi_limma <- function(psi_df, meta) {
  
  # Convert the PSI dataframe to a numeric matrix
  psi <- as.matrix(psi_df)
  storage.mode(psi) <- "numeric"
  
  # Match metadata to PSI columns
  sample_idx <- match(meta$names, colnames(psi))
  
  # Keep samples present in both objects
  keep <- !is.na(sample_idx)
  meta_sub <- meta[keep, , drop = FALSE]
  psi <- psi[, sample_idx[keep], drop = FALSE]
  
  # Remove samples with missing covariates
  valid_meta <- stats::complete.cases(
    meta_sub[, c("cell_type", "cell_line")]
  )
  meta_sub <- meta_sub[valid_meta, , drop = FALSE]
  psi <- psi[, valid_meta, drop = FALSE]
  
  # Set factor levels consistently
  time_levels <- c("D0", "D04", "D09", "D37")
  
  meta_sub$cell_type <- factor(
    as.character(meta_sub$cell_type),
    levels = time_levels
  )
  
  # Remove unused cell-line levels
  meta_sub$cell_line <- droplevels(
    factor(meta_sub$cell_line)
  )
  
  # Remove samples with invalid time points
  valid_time <- !is.na(meta_sub$cell_type)
  meta_sub <- meta_sub[valid_time, , drop = FALSE]
  psi <- psi[, valid_time, drop = FALSE]
  
  # Ensure D0 is the reference time point
  meta_sub$cell_type <- stats::relevel(
    meta_sub$cell_type,
    ref = "D0"
  )
  
  # Build the model design matrix
  design <- stats::model.matrix(
    ~ cell_type + cell_line,
    data = meta_sub
  )
  
  # Check that the model is estimable
  if (qr(design)$rank < ncol(design)) {
    stop("The design matrix is rank-deficient.")
  }
  
  # Check that all time points are represented
  if (!all(time_levels %in% as.character(meta_sub$cell_type))) {
    stop("Not all four time points are represented in the retained samples.")
  }
  
  # Define contrasts using the actual design coefficients
  coefficient_names <- colnames(design)
  
  time_coef <- c(
    D04 = "cell_typeD04",
    D09 = "cell_typeD09",
    D37 = "cell_typeD37"
  )
  
  if (!all(unname(time_coef) %in% coefficient_names)) {
    stop(
      paste(
        "Expected time coefficients not found.",
        "Available coefficients:",
        paste(coefficient_names, collapse = ", ")
      )
    )
  }
  
  # Construct the requested comparisons
  contrast_matrix <- limma::makeContrasts(
    D04_vs_D0 = cell_typeD04,
    D09_vs_D04 = cell_typeD09 - cell_typeD04,
    D37_vs_D09 = cell_typeD37 - cell_typeD09,
    D09_vs_D0 = cell_typeD09,
    D37_vs_D0 = cell_typeD37,
    levels = design
  )
  
  # Retain events with at least three observed PSI values
  # at each time point
  n_per_time <- vapply(
    time_levels,
    function(tp) {
      rowSums(
        !is.na(
          psi[, meta_sub$cell_type == tp, drop = FALSE]
        )
      )
    },
    numeric(nrow(psi))
  )
  
  keep_events <- apply(n_per_time >= 3, 1, all)
  psi <- psi[keep_events, , drop = FALSE]
  
  # Return an empty list if no events pass filtering
  if (nrow(psi) == 0) {
    return(list())
  }
  
  # Fit the linear model for each splicing event
  fit <- limma::lmFit(psi, design)
  
  # Estimate the requested contrasts
  fit_contrasts <- limma::contrasts.fit(
    fit,
    contrasts = contrast_matrix
  )
  
  # Apply empirical Bayes moderation
  fit_contrasts <- limma::eBayes(
    fit_contrasts,
    robust = TRUE,
    trend = TRUE
  )
  
  # Extract results for every contrast
  results <- lapply(
    colnames(contrast_matrix),
    function(contrast_name) {
      
      res <- limma::topTable(
        fit_contrasts,
        coef = contrast_name,
        number = Inf,
        sort.by = "P"
      )
      
      res |>
        tibble::rownames_to_column("event_id") |>
        dplyr::mutate(
          contrast = contrast_name,
          deltaPSI = logFC,
          deltaPSI_percentage_points = 100 * logFC,
          significant = !is.na(adj.P.Val) &
            adj.P.Val < 0.05
        ) |>
        dplyr::select(
          event_id,
          contrast,
          deltaPSI,
          deltaPSI_percentage_points,
          AveExpr,
          t,
          P.Value,
          adj.P.Val,
          B,
          significant
        )
    }
  )
  
  names(results) <- colnames(contrast_matrix)
  
  return(results)
}

# Run the analysis for every SUPPA2 event type
psi_results <- lapply(
  names(psi_list),
  function(event_type) {
    
    run_psi_limma(
      psi_df = psi_list[[event_type]],
      meta = meta
    )
  }
)

# Preserve the event-type names
names(psi_results) <- names(psi_list)

# Combine results across event types and contrasts
psi_results_all <- purrr::imap_dfr(
  psi_results,
  function(contrast_results, event_type) {
    
    purrr::imap_dfr(
      contrast_results,
      function(res, contrast_name) {
        dplyr::mutate(
          res,
          event_type = event_type,
          .before = 1
        )
      }
    )
  }
)

# Summarize significant events by event type and contrast
psi_summary <- psi_results_all |>
  dplyr::group_by(event_type, contrast) |>
  dplyr::summarise(
    tested_events = dplyr::n(),
    significant_events = sum(significant, na.rm = TRUE),
    .groups = "drop"
  )

# Event mapping
event_map <- read_csv("/home/allanca/neurodev_proj/suppa2/event_mapping.csv")

# Removing cols
txtogene_biotype <- txtogene_vh48 %>%
  dplyr::select(6, 8) %>%
  distinct()

# Removing duplicates
txtogene_biotype <- txtogene_biotype %>%
  dplyr::group_by(gene_name) %>%
  dplyr::summarise(
    transcript_type = dplyr::case_when(
      any(transcript_type == "protein_coding") ~ "protein_coding",
      any(transcript_type == "lncRNA") ~ "lncRNA",
      TRUE ~ dplyr::first(transcript_type)
    ),
    .groups = "drop"
  )

# Checking
txtogene_biotype %>%
  dplyr::count(gene_name) %>%
  dplyr::filter(n > 1)

# Adjusting col name
txtogene_biotype <- txtogene_biotype %>% 
  dplyr::rename("gene_type" = "transcript_type")

# Join gene biotype information to the event map
event_map <- event_map |>
  dplyr::left_join(
    txtogene_biotype,
    by = "gene_name"
  ) |>
  dplyr::select(
    event_id,
    gene_name,
    gene_type
  ) |>
  dplyr::distinct()

# Add gene annotations to the differential-splicing results
psi_results_all <- psi_results_all |>
  dplyr::left_join(
    event_map,
    by = "event_id"
  )

# Save the differential-splicing results
readr::write_csv(
  psi_results_all,
  "/home/allanca/neurodev_proj/suppa2/DSE_all.csv"
)


# 9. DSE plot ------------------------------------------------------------------
# Load the differential-splicing results
DSE_all <- readr::read_csv(
  "/home/allanca/neurodev_proj/suppa2/DSE_all.csv"
)

# Define the developmental transitions to display
comparison_levels <- c("D04_vs_D0", "D09_vs_D0", "D37_vs_D0")

# Define the labels for the developmental transitions
comparison_labels <- c(
  "D04_vs_D0" = "D0–D04",
  "D09_vs_D0" = "D0–D09",
  "D37_vs_D0" = "D0–D37"
)

# Define the order of splicing event types
event_levels <- c("A3", "A5", "AF", "AL", "MX", "RI", "SE")

# Define the order and labels of gene biotypes
gene_type_levels <- c("protein_coding", "lncRNA")

# Define the colors for PSI direction
direction_cols <- c(
  "Increased PSI" = "#C94C4C",
  "Decreased PSI" = "#3478A8"
)

# Define the colors for splicing event types
event_type_cols <- c(
  "A3" = "#4477AA",
  "A5" = "#66AADD",
  "AF" = "#228833",
  "AL" = "#88CCAA",
  "MX" = "#CCBB44",
  "RI" = "#EE6677",
  "SE" = "#AA3377"
)

# Filter significant differential splicing events for the selected transitions and biotypes
DSE_sig <- DSE_all |>
  dplyr::filter(
    adj.P.Val < 0.05,
    gene_type %in% gene_type_levels,
    contrast %in% comparison_levels,
    !is.na(deltaPSI),
    deltaPSI != 0
  ) |>
  dplyr::mutate(
    event_type = factor(event_type, levels = event_levels),
    gene_type = factor(gene_type, levels = gene_type_levels),
    contrast = factor(contrast, levels = comparison_levels),
    direction = dplyr::if_else(
      deltaPSI > 0,
      "Increased PSI",
      "Decreased PSI"
    )
  )

# Count unique significant events by transition, event type, biotype, and PSI direction
count_df <- DSE_sig |>
  dplyr::distinct(event_id, contrast, event_type, gene_type, direction) |>
  dplyr::count(
    contrast,
    event_type,
    gene_type,
    direction,
    name = "n"
  )

# Add zero-count combinations so that all event types appear in every panel
count_df <- tidyr::expand_grid(
  contrast = factor(comparison_levels, levels = comparison_levels),
  event_type = factor(event_levels, levels = event_levels),
  gene_type = factor(gene_type_levels, levels = gene_type_levels),
  direction = factor(
    names(direction_cols),
    levels = names(direction_cols)
  )
) |>
  dplyr::left_join(
    count_df,
    by = c("contrast", "event_type", "gene_type", "direction")
  ) |>
  dplyr::mutate(
    n = tidyr::replace_na(n, 0L),
    n_signed = dplyr::if_else(
      direction == "Increased PSI",
      as.numeric(n),
      -as.numeric(n)
    ),
    contrast_label = factor(
      comparison_labels[as.character(contrast)],
      levels = unname(comparison_labels[comparison_levels])
    )
  )

# Create labels for non-zero bars
count_labels <- count_df |>
  dplyr::filter(n > 0) |>
  dplyr::mutate(
    label_x = n_signed + dplyr::if_else(n_signed > 0, 0.35, -0.35),
    label_hjust = dplyr::if_else(n_signed > 0, 0, 1)
  )

# Create a data frame for the event-type legend
event_legend_df <- data.frame(
  event_type = factor(event_levels, levels = event_levels),
  x = seq_along(event_levels),
  y = 1
)

# Generate the diverging bar plot with shared x-scales within each gene-type column
pDSE_div <- ggplot2::ggplot(
  count_df,
  ggplot2::aes(x = n_signed, y = contrast_label, fill = direction)
) +
  ggplot2::geom_col(
    width = 0.7,
    colour = "white",
    linewidth = 0.25
  ) +
  ggplot2::geom_text(
    data = count_labels,
    ggplot2::aes(
      x = label_x,
      y = contrast_label,
      label = n,
      hjust = label_hjust
    ),
    inherit.aes = FALSE,
    size = 3,
    colour = "black"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "grey45",
    linewidth = 0.35
  ) +
  ggplot2::scale_fill_manual(
    name = "PSI direction",
    values = direction_cols,
    breaks = names(direction_cols),
    drop = FALSE
  ) +
  ggplot2::scale_x_continuous(
    breaks = scales::pretty_breaks(n = 4),
    labels = function(x) abs(x),
    expand = ggplot2::expansion(mult = c(0.6, 0.6))
  ) +
  ggplot2::labs(
    x = "Number of significant DSEs",
    y = NULL
  ) +
  ggh4x::facet_grid2(
    rows = ggplot2::vars(event_type),
    cols = ggplot2::vars(gene_type),
    scales = "free_x",
    strip = ggh4x::strip_themed(
      background_y = ggh4x::elem_list_rect(
        fill = unname(event_type_cols[event_levels]),
        colour = "white",
        linewidth = 0.4
      ),
      text_y = ggh4x::elem_list_text(
        colour = rep("white", length(event_levels)),
        face = "bold",
        angle = 0,
        size = 9
      )
    )
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    legend.text = ggplot2::element_text(
      face = "plain",
      size = 9
    ),
    axis.title.x = ggplot2::element_text(
      face = "plain",
      margin = ggplot2::margin(t = 8)
    ),
    # Rotate x-axis tick labels by 45 degrees
    axis.text.x = ggplot2::element_text(
      colour = "black",
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.line = ggplot2::element_line(
      colour = "black",
      linewidth = 0.35
    ),
    axis.ticks = ggplot2::element_line(
      colour = "black",
      linewidth = 0.3
    ),
    panel.spacing.x = grid::unit(0.8, "lines"),
    panel.spacing.y = grid::unit(0.35, "lines"),
    strip.text.x = ggplot2::element_text(
      face = "bold",
      colour = "black",
      size = 10,
      margin = ggplot2::margin(t = 5, b = 5)
    ),
    strip.text.y = ggplot2::element_text(
      face = "bold",
      colour = "white",
      size = 9
    ),
    strip.background = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(5, 10, 5, 5)
  )

# Create a separate event-type legend without adding extra y-axis values to the plot
event_legend_plot <- ggplot2::ggplot(
  event_legend_df,
  ggplot2::aes(x = x, y = y, colour = event_type)
) +
  ggplot2::geom_point(
    shape = 15,
    size = 3
  ) +
  ggplot2::scale_colour_manual(
    name = "Splicing event",
    values = event_type_cols,
    breaks = event_levels,
    drop = FALSE
  ) +
  ggplot2::guides(
    colour = ggplot2::guide_legend(
      order = 2,
      override.aes = list(
        shape = 15,
        size = 3
      )
    )
  ) +
  ggplot2::theme_void() +
  ggplot2::theme(
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    legend.text = ggplot2::element_text(
      face = "plain",
      size = 9
    )
  )

# Display the final plot
print(pDSE_div)

# Save the main plot as a PDF
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/DSE_barplot.pdf",
  plot = pDSE_div,
  width = 5,
  height = 5
)
