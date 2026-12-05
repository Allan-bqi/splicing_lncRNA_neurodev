#remotes::install_github("luciorq/isoformic")
#BiocManager::install("fishpond")
#BiocManager::install("tximport")
#BiocManager::install("tximeta")
#BiocManager::install("DESeq2")
#BiocManager::install('WGCNA')
#install.packages("remotes")
#install.packages("BiocManager")
#install.packages("igraph")
#install.packages(c("graphlayouts", 
#                   "ggraph",
#                   "ggforce"))
#install.packages("oaqc")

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
library(WGCNA)
library(igraph)
library(ggraph)
library(ggforce)
library(graphlayouts)
library(ggh4x)
library(packcircles)
library(ggrastr)


# 1. Uploading data ------------------------------------------------------------
# Enable multithreading
enableWGCNAThreads()

# Adjusting R
options(stringsAsFactors = FALSE)

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Removing rows
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 8)

# Load TPM matrix
TPM_df <- read.csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/tx_norm_counts.csv"
)

# Setting rownames
rownames(TPM_df) <- TPM_df$X
TPM_df$X <- NULL

# Inspect structure
head(TPM_df)
dim(TPM_df)

# Keep only expression columns
expr <- as.matrix(TPM_df)


# 2. Adjusting data ------------------------------------------------------------
# Detecting outliers
gsg <- goodSamplesGenes(t(TPM_df))
summary(gsg)
gsg$allOK         # Everything's fine if it returns TRUE

# Keep isoforms with TPM >= 1 in at least 25% of samples
keep_isoforms <- rowSums(expr >= 1) >= (0.25 * ncol(expr))

# Fitlering
expr <- expr[keep_isoforms, ]

# Inspecting
dim(expr)     # 38818 transcripts

# Log transform TPM
norm_expr <- log2(expr + 1)


# 3. Network construction ------------------------------------------------------ 
# Transposing
norm_expr <- t(norm_expr)

# Choose a set of soft-threshold powers
powers <- c(
  1:10,
  seq(from = 12, to = 50, by = 2)
)

# Call the network topology analysis function
sft <- pickSoftThreshold(
  norm_expr,
  powerVector = powers,
  networkType = "signed",
  verbose = 5
)

# Inspect
sft_data <- sft$fitIndices

# Visualization to pick power (1)
a1 <- ggplot(sft_data, aes(Power, SFT.R.sq, label = Power)) +
  geom_point() + 
  geom_text(nudge_y = 0.1) +
  geom_hline(yintercept = 0.8, color = "red") +
  labs(x = "Power", y = "Scale Free Topology Model Fit, signed R^2") +
  theme_classic()

# Visualization to pick power (2)
a2 <- ggplot(sft_data, aes(Power, mean.k., label = Power)) +
  geom_point() + 
  geom_text(nudge_y = 0.1) +
#  geom_hline(yintercept = 0.8, color = "red") +
  labs(x = "Power", y = "Mean Connectivity") +
  theme_classic()

# Combine plots
power_panel <- cowplot::plot_grid(
  a1,
  a2,
  ncol = 1,
  align = "v"
)

# Save
ggsave(
  filename = "/home/allanca/neurodev_proj/images/WGCNA_soft_threshold.pdf",
  plot = power_panel,
  width = 6,
  height = 7
)

# Select soft power
soft_power <- 12

# Making sure it's numeric
norm_expr[] <- sapply(norm_expr, as.numeric)

# Adjusting package for correlation function
temp_cor <- cor
cor <- WGCNA::cor

# Estimate modules
bwnet <- blockwiseModules(norm_expr,
                        maxBlockSize = 38818,
                        TOMType = "signed",
                        networkType = "signed",
                        power = soft_power,
                        mergeCutHeight = 0.25,
                        minModuleSize = 50,
                        numericLabels = FALSE,
                        randomSeed = 1234,
                        verbose = 3)

# Adjusting package for correlation function
cor <- temp_cor


# 4. Saving important parts ----------------------------------------------------
# Save WGCNA object
saveRDS(
  bwnet,
  file = "/home/allanca/neurodev_proj/neurodev_data/GSE249035/bwnet.rds"
)

# Module size dataframe
module_sizes <- sort(
  table(bwnet$colors),
  decreasing = TRUE
)

# Converting to dataframe
module_sizes_df <- data.frame(
  module = names(module_sizes),
  size = as.numeric(module_sizes)
)

# Saving df
write.csv(
  module_sizes_df,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_sizes.csv",
  row.names = FALSE
)

# Colors of each transcript
moduleColors <- bwnet$colors

# Getting the dataframe
moduleColors_df <- as.data.frame(moduleColors)

# Rownames to column
moduleColors_df <- moduleColors_df %>%
  tibble::rownames_to_column("transcript_name")

# Saving df
write.csv(
  moduleColors_df,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_transcripts.csv",
  row.names = FALSE
)

# Opening device to save
pdf(
  "/home/allanca/neurodev_proj/images/WGCNA_dendrogram.pdf",
  width = 3,
  height = 2
)

# Plot dendrogram
plotDendroAndColors(bwnet$dendrograms[[1]], cbind(bwnet$unmergedColors, bwnet$colors),
                    c("unmerged", "merged"),
                    dendroLabels = F,
                    addGuide = TRUE,
                    hang = 0.03,
                    guideHang = 0.05)

# Close device
dev.off()

# Get module eigengenes
module_eigengenes <- bwnet$MEs

# Rownames to column
module_eigengenes <- module_eigengenes %>%
  tibble::rownames_to_column("sample")

# Inspect
head(module_eigengenes)

# Save module eigengenes
write.csv(
  module_eigengenes,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_eigengenes.csv",
  row.names = F
)

# Saving network expression
write.csv(
  norm_expr,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/network_norm_expr.csv",
  row.names = T
)


# 5. Trait correlation ---------------------------------------------------------
# Read df
module_eigengenes <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_eigengenes.csv"
  )

# Inspect
head(module_eigengenes)

# Reading metadata
meta_df <- readr::read_csv("/home/allanca/neurodev_proj/neurodev_meta/GSE249035_meta.csv") |>
  dplyr::select(cell_line, cell_type, sex, names) |>
  dplyr::mutate(
    cell_line = base::gsub("-", "_", cell_line),
    sex = dplyr::recode(sex, "male" = "XY", "female" = "XX")
  ) |>
  dplyr::distinct()


# Create trait dataframe
trait_df <- module_eigengenes %>%
  
  # Match metadata
  dplyr::left_join(
    meta_df,
    by = c("sample" = "names")
  ) %>%
  
  # Convert differentiation day into numeric
  dplyr::mutate(
    
    day = as.numeric(
      stringr::str_remove(cell_type, "^D")
    ),
    
    # Binary variable
    sex = ifelse(
      sex == "XY",
      1,
      0
    )
  )

# Inspect
head(trait_df)

# Create eigengene matrix
ME_mat <- module_eigengenes %>%
  dplyr::select(-sample)

# Create trait matrix
trait_matrix <- trait_df %>%
  
  # Keep variables of interest
  dplyr::select(
    day,
    sex,
    cell_line
  ) %>%
  
  # Convert cell line into dummy variables
  cbind(
    stats::model.matrix(
      ~ cell_line - 1,
      data = .
    )
  ) %>%
  
  as.data.frame()

# Rename columns
colnames(trait_matrix) <- gsub(
  "^cell_line",
  "",
  colnames(trait_matrix)
)

# Inspect
head(trait_matrix)

# Remove third column
trait_matrix <- trait_matrix %>%
  dplyr::select(-3)

# Inspect
head(trait_matrix)

# Correlations
moduleTraitCor <- cor(
  
  x = ME_mat,
  
  y = trait_matrix,
  
  use = "pairwise.complete.obs",
  
  method = "pearson"
)

# P values
moduleTraitPvalue <- WGCNA::corPvalueStudent(
  
  moduleTraitCor,
  
  nSamples = nrow(ME_mat)
)

# Convert correlations into dataframe
module_day_cor <- data.frame(
  
  # Module names
  module = rownames(moduleTraitCor),
  
  # Correlation coefficients
  correlation = moduleTraitCor[, 1],
  
  # Correlation p-values
  pvalue = moduleTraitPvalue[, 1]
)

# Order modules by absolute correlation
module_day_cor <- module_day_cor %>%
  
  # Sort by strongest correlation
  dplyr::arrange(
    desc(
      abs(correlation)
    )
  )

# Inspect results
module_day_cor

# Save correlation results
write.csv(
  
  # Correlation dataframe
  module_day_cor,
  
  # Output file
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_day_correlation.csv",
  
  # Do not save row names
  row.names = FALSE
)

# Create significance labels
sig_labels <- ifelse(
  moduleTraitPvalue < 0.001,
  "***",
  ifelse(
    moduleTraitPvalue < 0.01,
    "**",
    ifelse(
      moduleTraitPvalue < 0.05,
      "*",
      "ns"
    )
  )
)

# Create matrix of labels
textMatrix <- matrix(
  
  # Correlation and significance
  paste0(
    round(moduleTraitCor, 2),
    "\n",
    sig_labels
  ),
  
  # Matrix dimensions
  nrow = nrow(moduleTraitCor),
  ncol = ncol(moduleTraitCor)
)

# Assign row names
rownames(textMatrix) <- rownames(moduleTraitCor)

# Assign column names
colnames(textMatrix) <- colnames(moduleTraitCor)

# Define color scale
col_fun <- circlize::colorRamp2(
  c(-1, 0, 1),
  c("#4575b4", "white", "#d73027")
)

# Open pdf device
pdf(
  
  # Output file
  "/home/allanca/neurodev_proj/images/WGCNA_trait_correlation_heatmap.pdf",
  
  # Width
  width = 5,
  
  # Height
  height = 5
)

# Create heatmap
ht <- ComplexHeatmap::Heatmap(
  
  # Correlation matrix
  as.matrix(moduleTraitCor),
  
  # Heatmap legend title
  name = "Correlation",
  
  # Color function
  col = col_fun,
  
  # Cell labels
  cell_fun = function(j, i, x, y, width, height, fill) {
    
    grid::grid.text(
      textMatrix[i, j],
      x,
      y,
      gp = grid::gpar(
        fontsize = 8,
        fontface = "bold"
      )
    )
  },
  
  # Cluster modules
  cluster_rows = TRUE,
  
  # Do not cluster trait
  cluster_columns = FALSE,
  
  # Move module names to right
  row_names_side = "right",
  
  # Keep trait name on top
  column_names_side = "top",
  
  # Make module names bold
  row_names_gp = grid::gpar(
    fontface = "bold"
  ),
  
  # Make trait name bold
  column_names_gp = grid::gpar(
    fontface = "bold"
  ),
  
  # Equal cell dimensions
  width = grid::unit(
    ncol(moduleTraitCor) * 8,
    "mm"
  ),
  
  height = grid::unit(
    nrow(moduleTraitCor) * 8,
    "mm"
  ),
  
  # Draw cell borders
  rect_gp = grid::gpar(
    col = "black",
    lwd = 0.5
  ),
  
  # Remove row title
  row_title = NULL,
  
  # Remove column title
  column_title = NULL
)

# Draw heatmap
ComplexHeatmap::draw(
  ht,
  heatmap_legend_side = "right"
)

# Close pdf device
dev.off()

# Create plotting dataframe
plot_df <- dplyr::bind_cols(
  
  # Trait information
  trait_df,
  
  # Module eigengenes
  module_eigengenes %>%
    dplyr::select(-sample)
)

# Convert to long format
plot_df_long <- plot_df %>%
  
  # Convert all module eigengenes except grey
  tidyr::pivot_longer(
    cols = dplyr::starts_with("ME"),
    names_to = "module",
    values_to = "eigengene"
  ) %>%
  
  # Remove grey module
  dplyr::filter(module != "MEgrey") %>%
  
  # Extract module color from eigengene name
  dplyr::mutate(
    module_color = sub("^ME", "", module)
  )

# Order modules alphabetically (or customize below)
plot_df_long$module <- factor(
  plot_df_long$module,
  levels = paste0(
    "ME",
    sort(unique(plot_df_long$module_color))
  )
)

# Plot
p <- ggplot2::ggplot(
  plot_df_long,
  ggplot2::aes(
    x = factor(day),
    y = eigengene,
    colour = module_color
  )
) +
  
  # Boxplots
  ggplot2::geom_boxplot(
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.5
  ) +
  
  # Individual samples
  ggplot2::geom_jitter(
    width = 0.15,
    size = 1,
    alpha = 0.6
  ) +
  
  # Use module names as colours
  ggplot2::scale_colour_identity() +
  
  # One panel per module
  ggplot2::facet_wrap(
    ~ module,
    ncol = 2,
    scales = "fixed"
  ) +
  
  # Labels
  ggplot2::labs(
    x = "Differentiation day",
    y = "Module eigengene"
  ) +
  
  # Theme
  ggplot2::theme_classic() +
  
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(
      face = "bold"
    )
  )

# Print
print(p)

# Save plot
ggplot2::ggsave(
  filename = base::paste0("/home/allanca/neurodev_proj/images/WGCNA_MEs_boxplot.pdf"),
  plot = p,
  width = 3,
  height = 6
)


# 6. Graph construction --------------------------------------------------------
# Reading data
bwnet <- readRDS("/home/allanca/neurodev_proj/neurodev_data/GSE249035/bwnet.rds")
norm_expr <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/network_norm_expr.csv")

# Adjusting
norm_expr <- norm_expr %>%
  column_to_rownames(var = "...1")

# Save base R correlation function
temp_cor <- cor

# Replace with WGCNA correlation
cor <- WGCNA::cor

# Compute adjacency matrix
adjacency_mat <- adjacency(
  norm_expr,
  power = soft_power,
  type = "signed"
)

# Removing genes from grey module
keep_genes <- bwnet$colors != "grey"
adjacency_mat <- adjacency_mat[
  keep_genes,
  keep_genes
]

# Restore base R correlation function
cor <- temp_cor

# Selecting adjacency threshold
adj_values <- adjacency_mat[
  upper.tri(adjacency_mat)
]

# Summarizing statistics
summary(adj_values)

# Define range of k values to evaluate
k_values <- 3:20

# Initialize results list
connectivity_results <- list()

# Loop through k values
for(k in k_values){
  
  # Copy adjacency matrix
  adj_sparse_tmp <- adjacency_mat
  
  # Keep only k strongest neighbors per transcript
  for(i in seq_len(nrow(adj_sparse_tmp))){
    
    # Extract edge weights
    x <- adj_sparse_tmp[i, ]
    
    # Remove self-edge
    x[i] <- -Inf
    
    # Identify k strongest neighbors
    keep <- order(
      x,
      decreasing = TRUE
    )[1:k]
    
    # Remove weaker edges
    adj_sparse_tmp[i, -c(i, keep)] <- 0
  }
  
  # Symmetrize matrix
  adj_sparse_tmp <- pmax(
    adj_sparse_tmp,
    t(adj_sparse_tmp)
  )
  
  # Remove diagonal
  diag(adj_sparse_tmp) <- 0
  
  # Build temporary graph
  g_tmp <- igraph::graph_from_adjacency_matrix(
    adj_sparse_tmp,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )
  
  # Compute connected components
  comp_tmp <- igraph::components(g_tmp)
  
  # Store metrics
  connectivity_results[[as.character(k)]] <- data.frame(
    k = k,
    n_components = comp_tmp$no,
    largest_component =
      max(comp_tmp$csize) /
      igraph::vcount(g_tmp),
    n_edges = igraph::ecount(g_tmp),
    mean_degree =
      mean(
        igraph::degree(g_tmp)
      ),
    transitivity =
      igraph::transitivity(
        g_tmp,
        type = "global"
      )
  )
}

# Combine results
connectivity_df <- dplyr::bind_rows(
  connectivity_results
)

# Inspect results table
print(connectivity_df)

# Select smallest k preserving at least 99% of nodes
selected_k <- connectivity_df %>%
  
  # Keep solutions preserving giant component
  dplyr::filter(
    largest_component >= 0.99
  ) %>%
  
  # Select sparsest solution
  dplyr::slice_min(
    order_by = k,
    n = 1
  ) %>%
  
  # Extract k
  dplyr::pull(k)

# Print selected k
selected_k

# Plot number of connected components
ggplot(
  connectivity_df,
  aes(
    x = k,
    y = n_components
  )
) +
  
  geom_line() +
  
  geom_point() +
  
  theme_bw() +
  
  labs(
    x = "k",
    y = "Number of components"
  )

# Plot giant component size
ggplot(
  connectivity_df,
  aes(
    x = k,
    y = largest_component
  )
) +
  
  geom_line() +
  
  geom_point() +
  
  geom_hline(
    yintercept = 0.99,
    linetype = 2
  ) +
  
  theme_bw() +
  
  labs(
    x = "k",
    y = "Largest component fraction"
  )

# Plot edge count
ggplot(
  connectivity_df,
  aes(
    x = k,
    y = n_edges
  )
) +
  
  geom_line() +
  
  geom_point() +
  
  theme_bw() +
  
  labs(
    x = "k",
    y = "Number of edges"
  )

# Plot mean degree
ggplot(
  connectivity_df,
  aes(
    x = k,
    y = mean_degree
  )
) +
  
  geom_line() +
  
  geom_point() +
  
  theme_bw() +
  
  labs(
    x = "k",
    y = "Mean degree"
  )

# Plot transitivity
ggplot(
  connectivity_df,
  aes(
    x = k,
    y = transitivity
  )
) +
  
  geom_line() +
  
  geom_point() +
  
  theme_bw() +
  
  labs(
    x = "k",
    y = "Global transitivity"
  )

# Use selected k
k <- selected_k

# Copy adjacency matrix
adj_sparse <- adjacency_mat

# Keep only k strongest neighbors per transcript
for(i in seq_len(nrow(adj_sparse))){
  
  # Extract edge weights
  x <- adj_sparse[i, ]
  
  # Remove self-edge
  x[i] <- -Inf
  
  # Identify strongest neighbors
  keep <- order(
    x,
    decreasing = TRUE
  )[1:k]
  
  # Remove weaker edges
  adj_sparse[i, -c(i, keep)] <- 0
}

# Symmetrize matrix
adj_sparse <- pmax(
  adj_sparse,
  t(adj_sparse)
)

# Remove diagonal
diag(adj_sparse) <- 0

# Build final graph
g <- igraph::graph_from_adjacency_matrix(
  adj_sparse,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

# Inspect graph
igraph::vcount(g)

# Inspect edge count
igraph::ecount(g)

# Compute connected components
comp <- igraph::components(g)

# Inspect component count
comp$no

# # Inspect giant component size
# max(comp$csize) /
#   igraph::vcount(g)

# Add module colors
module_colors <- bwnet$colors[
  keep_genes
]
V(g)$module <- module_colors

# Compute UMAP layout
coords <- graphlayouts::layout_with_sparse_stress(g,
  pivots = 100
)

# Create node dataframe
nodes <- data.frame(
  x = coords[,1],
  y = coords[,2],
  module = V(g)$module
)

# Compute module centroids and distances
nodes <- nodes %>%
  
  dplyr::group_by(module) %>%
  
  dplyr::mutate(
    cx = mean(x),
    cy = mean(y),
    dist = sqrt((x - cx)^2 + (y - cy)^2)
  ) %>%
  
  dplyr::ungroup()

# Keep only central nodes for hull computation
nodes_hull <- nodes %>%
  
  dplyr::group_by(module) %>%
  
  dplyr::filter(
    dist <= quantile(
      dist,
      probs = 0.4
    )
  ) %>%
  
  dplyr::ungroup()

# Plot network
p <- ggraph(
  g,
  layout = "manual",
  x = coords[,1],
  y = coords[,2]
) +
  
  # Draw edges
  geom_edge_link0(
    aes(alpha = weight),
    colour = "grey10"
  ) +
  
  # Draw nodes
  geom_node_point(
    aes(fill = module),
    shape = 21,
    size = 1.5,
    stroke = 0
  ) +
  
  # Highlight modules
  ggforce::geom_mark_hull(
    data = nodes_hull,
    aes(
      x = x,
      y = y,
      group = module,
      fill = module,
      label = module
    ),
    colour = NA,
    alpha = 0.2,
    concavity = 2,
    radius = unit(5, "mm")
  ) +
  
  # Use WGCNA colors directly
  scale_fill_identity() +
  
  # Edge transparency
  scale_edge_alpha(
    range = c(0.01, 0.1),
    guide = "none"
  ) +
  
  # Theme
  ggraph::theme_graph()

# Visualize
print(p)

# Save
ggsave(
  "/home/allanca/neurodev_proj/images/WGCNA_network_plot.pdf",
  plot = p,
  device = grDevices::cairo_pdf,
  width = 12,
  height = 6
)


# 7. Centrality metrics --------------------------------------------------------
# Read module eigengenes
module_eigengenes <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_eigengenes.csv"
  )

# Saving network expression
norm_expr <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/network_norm_expr.csv"
  )

# Reading df
tx_module <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_transcripts.csv"
  )

# Expression matrix (samples × transcripts)
expr <- as.matrix(norm_expr[, -1])
rownames(expr) <- norm_expr[[1]]

# Module eigengenes
MEs <- as.data.frame(module_eigengenes[, -1])
rownames(MEs) <- module_eigengenes$sample

# Reorder eigengenes to match expression matrix
MEs <- MEs[rownames(expr), ]

# Module membership
kME <- WGCNA::signedKME(
  datExpr = expr,
  datME = MEs,
  outputColumnName = "kME"
)

# Add transcript names to the kME table
kME <- kME |>
  tibble::rownames_to_column(var = "transcript_name")

# Join kME values with module assignments
kME_module <- dplyr::left_join(
  kME,
  tx_module,
  by = "transcript_name"
)

# Name of the kME column corresponding to each transcript's module
kME_col <- paste0("kME", kME_module$moduleColors)

# Extract the appropriate kME value for each transcript
kME_module$module_membership <-
  mapply(
    function(col, row) kME_module[row, col],
    col = kME_col,
    row = seq_len(nrow(kME_module))
  ) |>
  unlist(use.names = FALSE)

# Save dataframe
write.csv(
  kME_module,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_centrality.csv",
  row.names = FALSE
)

# Create trait dataframe from sample names
trait_df <- module_eigengenes %>%
  
  # Keep only sample column
  dplyr::select(sample) %>%
  
  # Extract differentiation day from sample name
  dplyr::mutate(
    
    # Keep everything before first "_"
    day = stringr::str_extract(
      sample,
      "^[^_]+"
    ),
    
    # Remove leading "D"
    day = stringr::str_remove(
      day,
      "^D"
    ),
    
    # Convert to numeric
    day = as.numeric(day)
  )

# Inspect trait dataframe
head(trait_df)

# Expression matrix (samples × transcripts)
expr <- as.matrix(norm_expr[, -1])
rownames(expr) <- norm_expr[[1]]

# Trait
trait <- trait_df$day
names(trait) <- trait_df$sample

# Ensure samples are in the same order
trait <- trait[rownames(expr)]

# Gene Significance
GS <- cor(
  expr,
  trait,
  use = "pairwise.complete.obs",
  method = "pearson"
)

# Converting
GS_df <- data.frame(
  transcript_name = colnames(expr),
  GS = as.vector(GS)
)

# Calculate p value
GS_pvalue <- WGCNA::corPvalueStudent(
  GS,
  nSamples = nrow(expr)
)

# Combining
GS_df <- data.frame(
  transcript_name = colnames(expr),
  GS = as.vector(GS),
  GS_pvalue = as.vector(GS_pvalue)
)

# Join with module information
GS_df <- GS_df |>
  dplyr::left_join(tx_module, by = "transcript_name")

# Membership vs significance
plot_df <- dplyr::left_join(
  kME_module,
  GS_df,
  by = c("transcript_name", "moduleColors")
)

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Removing rows
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 8)

# Join transcript type
plot_df <- plot_df %>%
  dplyr::left_join(
    txtogene_small,
    by = "transcript_name"
  )

# Color palette matching the module names
module_cols <- c(
  blue = "blue",
  brown = "brown",
  turquoise = "turquoise",
  yellow = "gold",
  green = "forestgreen",
  red = "red",
  pink = "deeppink",
  purple = "purple",
  black = "black",
  magenta = "magenta"
)

# Prepare plotting data
plot_df2 <- plot_df %>%
  
  # Remove grey module
  dplyr::filter(moduleColors != "grey") %>%
  
  # Combined hub score
  dplyr::mutate(
    hub_score = module_membership * abs(GS)
  )

# Save dataframe
write.csv(
  plot_df2,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_scores.csv",
  row.names = FALSE
)

# (Optional) Read df
plot_df2 <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_scores.csv"
  )

# Select top 3 lncRNAs from each module
labels_df <- plot_df2 %>%
  dplyr::filter(transcript_type == "lncRNA") %>%
  dplyr::group_by(moduleColors) %>%
  dplyr::slice_max(
    order_by = hub_score,
    n = 3,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()

# Plot
p2 <- ggplot2::ggplot(
  plot_df2,
  ggplot2::aes(
    x = module_membership,
    y = GS,
    colour = moduleColors
  )
) +
  
  # Rasterized points
  ggrastr::geom_point_rast(
    alpha = 0.1,
    size = 1.3,
    raster.dpi = 100
  ) +
  
  # Labels
  ggrepel::geom_label_repel(
    data = labels_df,
    ggplot2::aes(label = transcript_name),
    size = 2.8,
    
    # White label box
    fill = "white",
    color = "black",
    label.size = 0.25,
    label.r = grid::unit(0.15, "lines"),
    
    # Repulsion
    force = 20,
    force_pull = 0.03,
    max.overlaps = 15,
    
    # Spacing
    box.padding = 0.8,
    point.padding = 0.5,
    label.padding = grid::unit(0.2, "lines"),
    
    # Leader lines
    segment.color = "grey40",
    segment.size = 0.3,
    min.segment.length = 2,
    
    # Optimization
    max.time = 5,
    max.iter = 20000,
    
    show.legend = FALSE
  ) +
  
  # One panel per module
  ggplot2::facet_wrap(
    ~moduleColors,
    scales = "fixed",
    ncol = 5
  ) +
  
  # Use module colors
  ggplot2::scale_colour_manual(
    values = module_cols
  ) +
  
  ggplot2::theme_classic(base_size = 12) +
  
  ggplot2::theme(
    legend.position = "none",
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  ) +
  
  ggplot2::labs(
    x = "Module membership",
    y = "Gene significance"
  )

# Save figure
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/WGCNA_membership_signf.pdf",
  plot = p2,
  width = 8,
  height = 3.5
)


# 8. Module biotype content plot -----------------------------------------------
# Reading df
tx_module <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_transcripts.csv")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Removing rows
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 8)

# Join transcript type
tx_module_type <- tx_module %>%
 dplyr::left_join(
    txtogene_small,
    by = "transcript_name"
  )

# Remove transcripts belonging to the grey module
tx_module_plot <- tx_module_type %>%
  dplyr::filter(
    moduleColors != "grey"
  )

# Group transcript types into defined categories
tx_module_plot <- tx_module_plot %>%
  dplyr::mutate(
    transcript_type = dplyr::if_else(
      transcript_type %in% c(
        "protein_coding",
        "retained_intron",
        "lncRNA",
        "protein_coding_CDS_not_defined",
        "nonsense_mediated_decay"
      ),
      transcript_type,
      "Others"
    )
  )

# Calculate transcript proportions within each module
module_prop <- tx_module_plot %>%
  dplyr::count(
    moduleColors,
    transcript_type
  ) %>%
  dplyr::group_by(
    moduleColors
  ) %>%
  dplyr::mutate(
    proportion = n / sum(n)
  ) %>%
  dplyr::ungroup()

# Define transcript type colors
colors <- c(
  "protein_coding" = "#04F06A",
  "retained_intron" = "#F3E5CE",
  "lncRNA" = "#41521F",
  "protein_coding_CDS_not_defined" = "#6F315E",
  "nonsense_mediated_decay" = "#A882DD",
  "Others" = "#00120B"
)

# Compute total number of transcripts per module
module_prop <- module_prop %>%
  dplyr::group_by(
    moduleColors
  ) %>%
  dplyr::mutate(
    module_total = sum(n)
  ) %>%
  dplyr::ungroup()

# Define module order
module_order <- module_prop %>%
  dplyr::distinct(
    moduleColors,
    module_total
  ) %>%
  dplyr::arrange(
    module_total
  ) %>%
  dplyr::pull(
    moduleColors
  )

# Apply module order
module_prop <- module_prop %>%
  dplyr::mutate(
    moduleColors = factor(
      moduleColors,
      levels = module_order
    )
  )

# Build stacked horizontal barplot
p_module <- ggplot2::ggplot(
  module_prop,
  ggplot2::aes(
    x = proportion,
    y = moduleColors,
    fill = transcript_type
  )
) +
  
  # Draw stacked bars
  ggplot2::geom_col(
    width = 0.4,          # Thinner bars
    color = "black",
    linewidth = 0.20
  ) +
  
  # Convert to percentage scale
  ggplot2::scale_x_continuous(
    labels = scales::percent_format(),
    expand = ggplot2::expansion(
      mult = c(0, 0.02)
    )
  ) +
  
  # Apply transcript type colors
  ggplot2::scale_fill_manual(
    values = colors
  ) +
  
  # Labels
  ggplot2::labs(
    x = "Transcript proportion",
    y = "Module",
    fill = "Transcript type"
  ) +
  
  # Theme
  ggplot2::theme_classic(
    base_size = 14
  ) +
  
  # Customize appearance
  ggplot2::theme(
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    axis.text.x = ggplot2::element_text(
      size = 10
    ),
    axis.title.x = ggplot2::element_text(
      face = "bold",
      size = 11
    ),
    axis.title.y = ggplot2::element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 11
    ),
    legend.text = ggplot2::element_text(
      size = 9
    )
  )

# Visualize plot
p_module

# Save figure
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/WGCNA_biotype_composition.pdf",
  plot = p_module,
  width = 6,
  height = 5
)


# 9. Module enrichment ---------------------------------------------------------
# Set seed and parallel
set.seed(123)
#BiocParallel::register(BiocParallel::SerialParam())

# Reading dataframe
module_score <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_scores.csv"
  )

# Transcript → gene mapping
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta"
)

# Gene sets
genesets_list <- fgsea::gmtPathways(
  gmt.file = "/home/allanca/turrini_data/enrich_database_human/c5.go.bp.v2026.1.Hs.symbols.gmt"
)

# Combining datasets
det_enrich_input <- module_score

# Enrichment loop
enrich_list <- list()

# Modules to analyze
modules <- base::setdiff(base::unique(det_enrich_input$moduleColors), "grey")

# Iterate over modules
for (mod in modules) {
  
  # Name of the kME column for this module
  kME_col <- paste0("kME", mod)
  
  # Build input dataframe
  df_sub <- det_enrich_input |>
    dplyr::select(
      transcript_name,
      transcript_type,
      log2FC = dplyr::all_of(kME_col)
    )
  
  # Skip if too small
  if (base::nrow(df_sub) < 10) next
  
  # Run enrichment
  enrich_df <- run_enrichment(
    det_df = df_sub,
    genesets_list = genesets_list,
    tx_to_gene = txtogene_vh48,
    pval_cutoff = 0.05
  )
  
  # Skip empty result
  if (base::nrow(enrich_df) == 0) next
  
  # Convert list columns
  enrich_df[] <- lapply(enrich_df, function(x) {
    if (base::is.list(x)) {
      base::sapply(x, paste, collapse = ";")
    } else {
      x
    }
  })
  
  # Add metadata
  enrich_df <- enrich_df |>
    dplyr::mutate(
      module = mod
    )
  
  # Store
  enrich_list[[mod]] <- enrich_df
}

# Final dataframe
final_enrichment_df <- dplyr::bind_rows(enrich_list)

# Filter significant
final_enrichment_df_filt <- final_enrichment_df %>%
  dplyr::filter(padj < 0.05) %>%
  dplyr::filter(abs(NES) > 1)

# Adjusting pathway names
final_enrichment_df_filt <- final_enrichment_df_filt |>
  dplyr::mutate(
    path_clean = pathway |>
      stringr::str_remove("^GOBP_") |>
      stringr::str_replace_all("_", " ") |>
      stringr::str_to_lower())

# Save
utils::write.csv(
  final_enrichment_df_filt,
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_enrichment_GO_BP.csv",
  row.names = FALSE
)


# 10. Plot module enrichment ---------------------------------------------------
# Load the enrichment results
enrich_df <- readr::read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_enrichment_GO_BP.csv"
)

# Define module colours
module_cols <- c(
  blue = "#3C78A8",
  brown = "#9A6B4F",
  turquoise = "#35A7A0",
  yellow = "#D8B33E",
  green = "#4C956C",
  red = "#C65353",
  pink = "#D477A8",
  purple = "#8064A2",
  black = "#444444",
  magenta = "#B64F9B"
)

# Calculate negative log10 adjusted p-values
enrich_df <- enrich_df %>%
  dplyr::mutate(
    log10_padj = dplyr::if_else(
      !is.na(padj) & padj > 0,
      -log10(padj),
      NA_real_
    )
  )

# Filter protein-coding enrichment and select the six most significant positive pathways per module
plot_df <- enrich_df %>%
  dplyr::filter(
    experiment == "protein_coding",
    !is.na(NES),
    NES > 0,
    !is.na(padj),
    padj > 0,
    !is.na(path_clean),
    !is.na(size)
  ) %>%
  dplyr::group_by(module) %>%
  dplyr::slice_max(
    order_by = log10_padj,
    n = 6,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()

# Order modules according to the defined module colour palette
module_order <- names(module_cols)[
  names(module_cols) %in% as.character(unique(plot_df$module))
]

# Preserve any additional modules not specified in the colour palette
module_order <- c(
  module_order,
  setdiff(as.character(unique(plot_df$module)), module_order)
)

# Apply a neutral fallback colour to any additional modules
module_cols_plot <- module_cols

# Identify additional modules
extra_modules <- setdiff(
  as.character(unique(plot_df$module)),
  names(module_cols_plot)
)

# Assign fallback colours to additional modules
if (length(extra_modules) > 0) {
  module_cols_plot <- c(
    module_cols_plot,
    stats::setNames(
      rep("#777777", length(extra_modules)),
      extra_modules
    )
  )
}

# Order modules and pathways by significance within each module
plot_df <- plot_df %>%
  dplyr::mutate(
    module = factor(
      as.character(module),
      levels = module_order
    )
  ) %>%
  dplyr::arrange(
    module,
    dplyr::desc(log10_padj)
  ) %>%
  dplyr::group_by(module) %>%
  dplyr::mutate(
    path_module = paste(
      path_clean,
      as.character(module),
      sep = "__"
    )
  ) %>%
  dplyr::ungroup()

# Set pathway factor levels so the most significant pathway appears at the top of each module
plot_df <- plot_df %>%
  dplyr::mutate(
    path_module = factor(
      path_module,
      levels = rev(unique(path_module))
    )
  )

# Create module-specific facet strip backgrounds
strip_fills <- lapply(
  module_cols_plot[levels(plot_df$module)],
  function(col) {
    ggplot2::element_rect(
      fill = col,
      colour = NA
    )
  }
)

# Create the lollipop plot
p1 <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x = log10_padj,
    y = path_module
  )
) +
  # Draw horizontal stems from zero to each enrichment value
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = log10_padj,
      yend = path_module
    ),
    colour = "#B8B8B8",
    linewidth = 0.7,
    lineend = "round"
  ) +
  # Display pathway enrichment as circles
  ggplot2::geom_point(
    ggplot2::aes(
      size = size,
      colour = NES
    ),
    alpha = 1
  ) +
  # Separate pathways by WGCNA module
  ggh4x::facet_grid2(
    module ~ .,
    scales = "free_y",
    space = "free_y",
    drop = TRUE,
    strip = ggh4x::strip_themed(
      background_y = strip_fills,
      text_y = list(
        ggplot2::element_text(
          colour = "white",
          face = "bold",
          size = 10
        )
      )
    )
  ) +
  # Remove module suffixes from pathway labels
  ggplot2::scale_y_discrete(
    labels = function(x) sub("__.*$", "", x),
    expand = ggplot2::expansion(add = 0.5)
  ) +
  # Adjust the horizontal axis
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = c(0.02, 0.08)),
    breaks = scales::breaks_pretty(n = 5)
  ) +
  # Scale circle areas according to transcript set size
  ggplot2::scale_size_area(
    name = "Transcript set size",
    max_size = 5,
    breaks = scales::breaks_pretty(n = 7)
  ) +
  # Represent normalized enrichment scores using a continuous colour gradient
  ggplot2::scale_colour_gradient(
    low = "#E3F3EA",
    high = "#58B580",
    name = "NES"
  ) +
  # Define axis labels
  ggplot2::labs(
    x = expression(-log[10]("adjusted p-value")),
    y = NULL
  ) +
  # Apply a clean publication-style theme
  ggplot2::theme_classic(
    base_size = 11
  ) +
  # Refine plot appearance
  ggplot2::theme(
    strip.placement = "outside",
    strip.text.y.left = ggplot2::element_text(
      angle = 0,
      face = "bold",
      size = 9,
      margin = ggplot2::margin(4, 5, 4, 5)
    ),
    strip.background = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(
      colour = "#222222",
      size = 8.5,
      lineheight = 0.95
    ),
    axis.text.x = ggplot2::element_text(
      colour = "#222222",
      size = 9
    ),
    axis.title.x = ggplot2::element_text(
      face = "bold",
      size = 10,
      margin = ggplot2::margin(t = 8)
    ),
    axis.line = ggplot2::element_line(
      colour = "#333333",
      linewidth = 0.35
    ),
    axis.ticks = ggplot2::element_line(
      colour = "#333333",
      linewidth = 0.3
    ),
    panel.grid.major.x = ggplot2::element_line(
      colour = "#E6E6E6",
      linewidth = 0.35
    ),
    panel.grid.minor = ggplot2::element_blank(),
    panel.spacing.y = grid::unit(0.5, "lines"),
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 9
    ),
    legend.text = ggplot2::element_text(
      size = 8.5
    ),
    legend.key = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(
      t = 5,
      r = 8,
      b = 5,
      l = 5
    )
  )

# Display the plot
p1

# Save figure
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/WGCNA_mod_enrich.pdf",
  plot = p1,
  width = 6,
  height = 8
)


# 11. Read data for main plots -------------------------------------------------
# Reading df
tx_module <- read_csv("/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_transcripts.csv")

# Accessing reference transcriptome (dictionary)
txtogene_vh48 <- isoformic::make_tx_to_gene(
  file_path = "data-raw/gencode.v48.transcripts.fa.gz",
  file_type = "fasta")

# Removing rows
txtogene_small <- txtogene_vh48 %>%
  dplyr::select(5, 8)

# Join transcript type
tx_module_type <- tx_module %>%
  dplyr::left_join(
    txtogene_small,
    by = "transcript_name"
  )

# Remove transcripts belonging to the grey module
tx_module_plot <- tx_module_type %>%
  dplyr::filter(
    moduleColors != "grey"
  )

# Group transcript types into defined categories
tx_module_plot <- tx_module_plot %>%
  dplyr::mutate(
    transcript_type = dplyr::if_else(
      transcript_type %in% c(
        "protein_coding",
        "retained_intron",
        "lncRNA",
        "protein_coding_CDS_not_defined",
        "nonsense_mediated_decay"
      ),
      transcript_type,
      "Others"
    )
  )

# Read score df
score_df <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_scores.csv"
)

# Read eigengene df
module_eigengenes <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/module_eigengenes.csv"
  )

# Read priorization dataframe
tx_of_interest <- read_csv(
  "/home/allanca/neurodev_proj/neurodev_data/GSE249035/overlap_tables/transcripts_shared_all_3_phases.csv"
)


# 12. Circle packing -----------------------------------------------------------
# Define the output path
figure_path <- "/home/allanca/neurodev_proj/images"

# Define the transparency of circle fills
circle_alpha <- 0.6

# Define how tightly the inner circles fill each module
inner_fill_factor <- 0.96

# Count transcripts in each module
module_counts <- tx_module_plot |>
  dplyr::filter(!is.na(moduleColors), !is.na(transcript_name)) |>
  dplyr::distinct(transcript_name, .keep_all = TRUE) |>
  dplyr::count(moduleColors, name = "n") |>
  dplyr::arrange(dplyr::desc(n))

# Count transcripts of each biotype within each module
biotype_counts <- tx_module_plot |>
  dplyr::filter(
    !is.na(moduleColors),
    !is.na(transcript_name),
    !is.na(transcript_type)
  ) |>
  dplyr::distinct(transcript_name, .keep_all = TRUE) |>
  dplyr::count(moduleColors, transcript_type, name = "n")

# Calculate the outer circle layout using module sizes
module_layout <- packcircles::circleProgressiveLayout(
  module_counts$n,
  sizetype = "area"
)

# Combine module names, sizes, and circle coordinates
module_circles <- dplyr::bind_cols(
  module_counts,
  module_layout
)

# Define the known biotype colors
biotype_palette <- c(
  "protein_coding" = "#04F06A",
  "retained_intron" = "#F3E5CE",
  "lncRNA" = "#41521F",
  "protein_coding_CDS_not_defined" = "#6F315E",
  "nonsense_mediated_decay" = "#A882DD",
  "Others" = "#00120B"
)

# Identify all biotypes present in the data
biotype_levels <- sort(unique(biotype_counts$transcript_type))

# Assign additional colors to biotypes not explicitly defined above
other_biotypes <- setdiff(
  biotype_levels,
  names(biotype_palette)
)

# Extend the palette when additional biotypes are present
if (length(other_biotypes) > 0) {
  biotype_palette <- c(
    biotype_palette,
    stats::setNames(
      scales::hue_pal()(length(other_biotypes)),
      other_biotypes
    )
  )
}

# Initialize the inner circle data frame
inner_circles <- data.frame()

# Generate a separate circle layout for each module
for (i in seq_len(nrow(module_circles))) {
  
  # Retrieve the current module
  current_module <- module_circles$moduleColors[i]
  
  # Subset the biotype counts for the current module
  current_biotypes <- biotype_counts |>
    dplyr::filter(moduleColors == current_module) |>
    dplyr::arrange(dplyr::desc(n))
  
  # Skip modules without identifiable biotypes
  if (nrow(current_biotypes) == 0) {
    next
  }
  
  # Calculate the initial circle packing layout
  inner_layout <- packcircles::circleProgressiveLayout(
    current_biotypes$n,
    sizetype = "area"
  )
  
  # Calculate the maximum extent of the inner circle packing
  inner_extent <- max(
    sqrt(inner_layout$x^2 + inner_layout$y^2) +
      inner_layout$radius
  )
  
  # Scale the circles to the largest size that fits the module
  scale_factor <- 0.99 *
    module_circles$radius[i] /
    inner_extent
  
  # Position the inner circles relative to the module center
  current_inner <- dplyr::bind_cols(
    current_biotypes,
    inner_layout
  ) |>
    dplyr::mutate(
      x = module_circles$x[i] + x * scale_factor,
      y = module_circles$y[i] + y * scale_factor,
      radius = radius * scale_factor
    )
  
  # Append the inner circles to the complete data frame
  inner_circles <- dplyr::bind_rows(
    inner_circles,
    current_inner
  )
}

# Create the circle packing figure
p_circlepack <- ggplot2::ggplot() +
  
  # Fill the entire module interior with its WGCNA module color
  ggforce::geom_circle(
    data = module_circles,
    ggplot2::aes(
      x0 = x,
      y0 = y,
      r = radius,
      fill = moduleColors
    ),
    colour = NA,
    alpha = 0.2
  ) +
  
  # Draw the biotype circles over the module-colored backgrounds
  ggforce::geom_circle(
    data = inner_circles,
    ggplot2::aes(
      x0 = x,
      y0 = y,
      r = radius,
      fill = transcript_type
    ),
    colour = "white",
    linewidth = 0.3,
    alpha = 0.9
  ) +
  
  # Draw opaque module-colored boundaries on top
  ggforce::geom_circle(
    data = module_circles,
    ggplot2::aes(
      x0 = x,
      y0 = y,
      r = radius,
      colour = moduleColors
    ),
    fill = NA,
    linewidth = 0.9,
    alpha = 1
  ) +
  
  # Label each module near the top of its circle
  ggplot2::geom_text(
    data = module_circles,
    ggplot2::aes(
      x = x,
      y = y + radius * 0.72,
      label = moduleColors
    ),
    colour = "black",
    fontface = "bold",
    size = 3
  ) +
  
  # Define the biotype and module background fill colors
  ggplot2::scale_fill_manual(
    values = c(
      biotype_palette,
      stats::setNames(
        module_circles$moduleColors,
        module_circles$moduleColors
      )
    ),
    breaks = biotype_levels,
    name = "Transcript biotype"
  ) +
  
  # Map module boundaries to their original WGCNA colors
  ggplot2::scale_colour_manual(
    values = stats::setNames(
      module_circles$moduleColors,
      module_circles$moduleColors
    ),
    guide = "none"
  ) +
  
  # Preserve circular geometry
  ggplot2::coord_equal(
    clip = "off"
  ) +
  
  # Remove axes and background elements
  ggplot2::theme_void(
    base_size = 11
  ) +
  
  # Format the legend and spacing
  ggplot2::theme(
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    legend.text = ggplot2::element_text(
      size = 9
    ),
    plot.margin = ggplot2::margin(
      8, 8, 8, 8
    )
  )

# Display the circle packing figure
print(p_circlepack)

# Save the figure as a vector PDF
ggplot2::ggsave(
  filename = file.path(
    figure_path,
    "WGCNA_module_circlepacking.pdf"
  ),
  plot = p_circlepack,
  width = 6,
  height = 4)


# 13. Eigengene correlation ----------------------------------------------------
# Define the output path
figure_path <- "/home/allanca/neurodev_proj/images"

# Identify the module eigengene columns
me_cols <- names(module_eigengenes)[
  grepl("^ME", names(module_eigengenes))
]

# Exclude the grey category because it represents unassigned transcripts
me_cols <- setdiff(
  me_cols,
  "MEgrey"
)

# Extract the eigengene matrix
me_data <- module_eigengenes |>
  dplyr::select(dplyr::all_of(me_cols)) |>
  as.data.frame()

# Calculate pairwise Pearson correlations across samples
me_cor <- stats::cor(
  me_data,
  use = "pairwise.complete.obs",
  method = "pearson"
)

# Initialize the matrix for pairwise p-values
me_p <- matrix(
  NA_real_,
  nrow = length(me_cols),
  ncol = length(me_cols),
  dimnames = list(me_cols, me_cols)
)

# Calculate p-values for every pair of module eigengenes
for (i in seq_along(me_cols)) {
  
  # Iterate over the module eigengenes to compare
  for (j in seq_along(me_cols)) {
    
    # Identify samples with complete observations for the pair
    valid_samples <- stats::complete.cases(
      me_data[[me_cols[i]]],
      me_data[[me_cols[j]]]
    )
    
    # Extract the paired observations
    x <- me_data[[me_cols[i]]][valid_samples]
    y <- me_data[[me_cols[j]]][valid_samples]
    
    # Calculate the p-value when sufficient observations are available
    if (
      length(x) >= 3 &&
      stats::sd(x) > 0 &&
      stats::sd(y) > 0
    ) {
      
      # Perform a two-sided Pearson correlation test
      me_p[i, j] <- stats::cor.test(
        x,
        y,
        method = "pearson",
        alternative = "two.sided"
      )$p.value
    }
  }
}

# Calculate hierarchical clustering from the correlation matrix
me_hclust <- stats::hclust(
  stats::as.dist(1 - me_cor),
  method = "average"
)

# Extract the module ordering from hierarchical clustering
me_order <- colnames(me_cor)[
  me_hclust$order
]

# Convert the correlation matrix into a plotting data frame
cor_df <- as.data.frame(
  as.table(me_cor)
)

# Rename the correlation columns
names(cor_df) <- c(
  "module_x",
  "module_y",
  "correlation"
)

# Convert the p-value matrix into a plotting data frame
p_df <- as.data.frame(
  as.table(me_p)
)

# Rename the p-value columns
names(p_df) <- c(
  "module_x",
  "module_y",
  "p_value"
)

# Combine the correlations and p-values
cor_df <- cor_df |>
  dplyr::left_join(
    p_df,
    by = c("module_x", "module_y")
  )

# Apply hierarchical ordering and prepare separate text labels
cor_df <- cor_df |>
  dplyr::mutate(
    module_x = as.character(module_x),
    module_y = as.character(module_y),
    correlation_label = sprintf(
      "%.2f",
      correlation
    ),
    significance = dplyr::case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    label_colour = ifelse(
      abs(correlation) >= 0.55,
      "white",
      "black"
    ),
    module_x = factor(
      module_x,
      levels = me_order
    ),
    module_y = factor(
      module_y,
      levels = rev(me_order)
    )
  )

# Retain only the diagonal and lower triangle of the heatmap
cor_df <- cor_df |>
  dplyr::mutate(
    x_index = match(
      as.character(module_x),
      me_order
    ),
    y_index = match(
      as.character(module_y),
      rev(me_order)
    )
  ) |>
  dplyr::filter(
    x_index >= length(me_order) - y_index + 1
  )

# Create the module eigengene correlation heatmap
p_ME_cor <- ggplot2::ggplot(
  cor_df,
  ggplot2::aes(
    x = module_x,
    y = module_y,
    fill = correlation
  )
) +
  
  # Draw one tile per retained module pair
  ggplot2::geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  
  # Display the Pearson correlation coefficient higher in each tile
  ggplot2::geom_text(
    ggplot2::aes(
      label = correlation_label,
      colour = label_colour,
      y = as.numeric(module_y) + 0.20
    ),
    size = 3
  ) +
  
  # Display significance stars farther below the coefficient
  ggplot2::geom_text(
    data = dplyr::filter(
      cor_df,
      significance != ""
    ),
    ggplot2::aes(
      x = module_x,
      y = as.numeric(module_y) - 0.20,
      label = significance,
      colour = label_colour
    ),
    size = 3,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  
  # Use a diverging color scale centered at zero
  ggplot2::scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#C64E52",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    name = "Pearson\ncorrelation"
  ) +
  
  # Use contrasting text colors for readability
  ggplot2::scale_colour_identity() +
  
  # Place the column labels at the top
  ggplot2::scale_x_discrete(
    position = "top",
    labels = function(x) sub("^ME", "", x),
    expand = c(0, 0)
  ) +
  
  # Display module names on the rows
  ggplot2::scale_y_discrete(
    labels = function(x) sub("^ME", "", x),
    expand = c(0, 0)
  ) +
  
  # Preserve square cells
  ggplot2::coord_fixed() +
  
  # Add axis labels
  ggplot2::labs(
    x = NULL,
    y = NULL
  ) +
  
  # Apply a clean scientific figure theme
  ggplot2::theme_classic(
    base_size = 11
  ) +
  
  # Refine axis labels, legend, and grid
  ggplot2::theme(
    axis.line = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 0,
      vjust = 0,
      colour = "black",
      face = "bold",
      size = 10
    ),
    axis.text.y = ggplot2::element_text(
      colour = "black",
      face = "bold",
      size = 10
    ),
    legend.position = "right",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 10
    ),
    legend.text = ggplot2::element_text(
      size = 9
    ),
    plot.margin = ggplot2::margin(
      8, 8, 8, 8
    )
  )

# Display the correlation heatmap
print(p_ME_cor)

# Save the heatmap as a vector PDF
ggplot2::ggsave(
  filename = file.path(
    figure_path,
    "WGCNA_eigengene_correlation.pdf"
  ),
  plot = p_ME_cor,
  width = 6,
  height = 4,
  units = "in",
  device = grDevices::cairo_pdf
)


# 14. Priorization plot --------------------------------------------------------
# Define the reference set for other transcripts in the same module
ref_df <- score_df

# Select lncRNAs of interest and retain their direction
lnc_ids <- tx_of_interest |>
  dplyr::filter(
    transcript_type == "lncRNA"
  ) |>
  dplyr::distinct(
    transcript_name,
    direction
  )

# Match priority lncRNAs to their module membership and gene significance scores
prio <- lnc_ids |>
  dplyr::inner_join(
    score_df |>
      dplyr::select(
        transcript_name,
        module = moduleColors,
        kME = module_membership,
        GS,
        GS_pvalue
      ),
    by = "transcript_name"
  )

# Identify lncRNAs that were not found in the score data
miss <- setdiff(
  lnc_ids$transcript_name,
  prio$transcript_name
)

# Report lncRNAs missing from the score data
if (length(miss)) {
  base::message(
    "Not found in score_df: ",
    base::paste(miss, collapse = ", ")
  )
}

# Identify priority lncRNAs assigned to the grey module
grey_ids <- prio$transcript_name[
  prio$module == "grey"
]

# Report and remove lncRNAs assigned to the grey module
if (any(prio$module == "grey")) {
  base::message(
    "Dropping grey (unassigned): ",
    base::paste(grey_ids, collapse = ", ")
  )
  
  # Exclude transcripts without an assigned WGCNA module
  prio <- dplyr::filter(
    prio,
    module != "grey"
  )
}

# Calculate reference statistics for each module
ref_stats <- ref_df |>
  dplyr::group_by(
    module = moduleColors
  ) |>
  dplyr::summarise(
    n_mod = dplyr::n(),
    q05 = stats::quantile(module_membership, 0.05),
    q25 = stats::quantile(module_membership, 0.25),
    q50 = stats::quantile(module_membership, 0.50),
    q75 = stats::quantile(module_membership, 0.75),
    q95 = stats::quantile(module_membership, 0.95),
    .groups = "drop"
  )

# Rank transcripts within each module by descending module membership
ref_rank <- ref_df |>
  dplyr::group_by(
    moduleColors
  ) |>
  dplyr::mutate(
    rank = dplyr::min_rank(
      dplyr::desc(module_membership)
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::select(
    transcript_name,
    rank
  )

# Add module reference statistics and transcript ranks to priority lncRNAs
prio <- prio |>
  dplyr::left_join(
    ref_stats,
    by = "module"
  ) |>
  dplyr::left_join(
    ref_rank,
    by = "transcript_name"
  )

# Order modules by the mean gene significance of highlighted lncRNAs
mod_order <- prio |>
  dplyr::group_by(
    module
  ) |>
  dplyr::summarise(
    m = base::mean(GS),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(m)
  ) |>
  dplyr::pull(
    module
  )

# Set module and transcript ordering and prepare plotting labels
prio <- prio |>
  dplyr::mutate(
    module = base::factor(
      module,
      levels = mod_order
    )
  ) |>
  dplyr::arrange(
    module,
    dplyr::desc(kME)
  ) |>
  dplyr::mutate(
    transcript_name = base::factor(
      transcript_name,
      levels = rev(base::as.character(transcript_name))
    ),
    direction = base::factor(
      direction,
      levels = c("UP", "DOWN")
    ),
    gs_sig = GS_pvalue < 0.05,
    lab_rank = base::paste0(
      "#",
      rank,
      " / ",
      base::format(n_mod, big.mark = ",")
    )
  )

# Extract module names for the facet strips
mod_cols <- levels(prio$module)

# Prepare module labels with the total number of reference transcripts
mod_lab <- prio |>
  dplyr::distinct(
    module,
    n_mod
  ) |>
  dplyr::mutate(
    lab = base::paste0(
      module,
      "\n(n = ",
      base::format(n_mod, big.mark = ","),
      ")"
    )
  )

# Create a named vector of module facet labels
mod_lab_vec <- stats::setNames(
  mod_lab$lab,
  base::as.character(mod_lab$module)
)

# Define a function to select contrasting text colors for module strips
txt_col <- function(cols) {
  
  # Calculate perceived luminance for each module color
  lum <- base::apply(
    grDevices::col2rgb(cols),
    2,
    function(x) {
      0.299 * x[1] + 0.587 * x[2] + 0.114 * x[3]
    }
  )
  
  # Use black text for light colors and white text for dark colors
  base::ifelse(
    lum > 140,
    "black",
    "white"
  )
}

# Create module-specific facet strip backgrounds and text
strip <- ggh4x::strip_themed(
  background_y = ggh4x::elem_list_rect(
    fill = mod_cols,
    colour = NA
  ),
  text_y = ggh4x::elem_list_text(
    colour = txt_col(mod_cols),
    face = "bold",
    angle = 0
  )
)

# Define the horizontal position of the transcript rank labels
x_text <- base::max(
  prio$kME,
  prio$q95
) + 0.05

# Define a symmetric color scale for gene significance
gs_lim <- base::ceiling(
  base::max(base::abs(prio$GS)) * 10
) / 10

# Create panel B showing lncRNA module membership and gene significance
p_B <- ggplot2::ggplot(
  prio,
  ggplot2::aes(
    y = transcript_name
  )
) +
  
  # Show the 5th–95th percentile range of module membership
  ggplot2::geom_linerange(
    ggplot2::aes(
      xmin = q05,
      xmax = q95
    ),
    colour = "grey85",
    linewidth = 1.2
  ) +
  
  # Highlight the interquartile range of module membership
  ggplot2::geom_linerange(
    ggplot2::aes(
      xmin = q25,
      xmax = q75
    ),
    colour = "grey65",
    linewidth = 3.5
  ) +
  
  # Mark the median module membership
  ggplot2::geom_point(
    ggplot2::aes(
      x = q50
    ),
    shape = "|",
    size = 3,
    colour = "white"
  ) +
  
  # Display each priority transcript using module membership and gene significance
  ggplot2::geom_point(
    ggplot2::aes(
      x = kME,
      fill = GS,
      shape = direction,
      colour = gs_sig
    ),
    size = 3.8,
    stroke = 0.9
  ) +
  
  # Label each transcript with its rank and module size
  ggplot2::geom_text(
    ggplot2::aes(
      x = x_text,
      label = lab_rank
    ),
    hjust = 0,
    size = 2.8,
    colour = "grey25"
  ) +
  
  # Define point shapes for upregulated and downregulated transcripts
  ggplot2::scale_shape_manual(
    values = c(
      UP = 24,
      DOWN = 25
    ),
    name = "Direction"
  ) +
  
  # Distinguish nominally significant and nonsignificant gene significance scores
  ggplot2::scale_colour_manual(
    values = c(
      `TRUE` = "black",
      `FALSE` = "grey65"
    ),
    labels = c(
      `TRUE` = "p < 0.05",
      `FALSE` = "n.s."
    ),
    name = "GS (nominal p)"
  ) +
  
  # Map gene significance to a diverging color scale
  ggplot2::scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-gs_lim, gs_lim),
    name = "Gene\nsignificance"
  ) +
  
  # Define the module membership axis and reserve space for rank labels
  ggplot2::scale_x_continuous(
    breaks = seq(-1, 1, 0.2),
    expand = ggplot2::expansion(
      mult = c(0.03, 0.30)
    )
  ) +
  
  # Facet transcripts by module using module-specific strip colors
  ggh4x::facet_grid2(
    module ~ .,
    scales = "free_y",
    space = "free_y",
    strip = strip,
    labeller = ggplot2::as_labeller(mod_lab_vec)
  ) +
  
  # Arrange the legends and customize the displayed symbols
  ggplot2::guides(
    fill = ggplot2::guide_colourbar(
      order = 1,
      barheight = 3
    ),
    shape = ggplot2::guide_legend(
      order = 2,
      override.aes = list(
        fill = "grey80"
      )
    ),
    colour = ggplot2::guide_legend(
      order = 3,
      override.aes = list(
        shape = 21,
        fill = "grey80"
      )
    )
  ) +
  
  # Set the axis labels
  ggplot2::labs(
    x = "Module membership (kME)",
    y = NULL
  ) +
  
  # Apply the clean scientific figure theme
  ggplot2::theme_classic(
    base_size = 10
  ) +
  
  # Refine axes, panel spacing, grid lines, and legend placement
  ggplot2::theme(
    axis.line.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_line(
      colour = "grey94",
      linewidth = 0.3
    ),
    panel.spacing.y = grid::unit(
      3,
      "pt"
    ),
    legend.position = "right")

# Display panel B
print(p_B)

# Save panel B as a vector PDF
ggplot2::ggsave(
  filename = "/home/allanca/neurodev_proj/images/WGCNA_lncRNA_bullet.pdf",
  plot = p_B,
  width = 6.5,
  height = 4)
