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
# Set the path
path <- "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/Temp_only/"

# Get list of CSV files
csv_files <- list.files(path, pattern = "\\.csv$", full.names = TRUE)

# Read all CSV files into a named list
csv_list <- lapply(csv_files, read.csv)

# Name each element of the list using the file name (without extension)
names(csv_list) <- tools::file_path_sans_ext(basename(csv_files))

# Optional: check the names
print(names(csv_list))


# 2. Merging dataframes --------------------------------------------------------
# Add comparison column and combine all data frames
df_list <- mapply(function(df, name) {
  comparison <- regmatches(name, regexpr("D\\d+_D\\d+", name))
  df$comparison <- comparison
  return(df)
}, csv_list, names(csv_list), SIMPLIFY = FALSE)

# Combine into one data frame
full_df <- do.call(rbind, df_list)

# Optional: view result
head(full_df)

# Saving full df
write.csv(full_df, file = "/home/allanca/neurodev_proj/neurodev_data/GSE249035/DET_tables/DET_full_df.csv", 
          row.names = FALSE)