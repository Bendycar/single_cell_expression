#!/usr/bin/env R
library(tidyverse)
library(ComplexHeatmap)
source("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/R/common.R")

# Variant of the heatmap script that accepts a pre-subsetted expression matrix 
# Also rewritten to work with only one input file

transform <- commandArgs(trailingOnly = TRUE)[1]
region <- commandArgs(trailingOnly = TRUE)[2]
species <- commandArgs(trailingOnly = TRUE)[3]
min_expression <- as.numeric(commandArgs(trailingOnly = TRUE)[4])
expression <- read_csv("./data/expression_matrix_raw_subset.csv") # Pre-subsetted in python script
metadata <- read_csv("./data/metadata.csv")

expression <- filter_low_expression(expression, min_expression)
if (transform == "normalized") {
  expression <- read_csv("./data/expression_matrix_log2_subset.csv") %>%
    select(all_of(colnames(expression)))
}
membership <- get_membership_file(species)
lookup <- get_lookup_file(species, region)
cell_labels <- label_cells(metadata, species, lookup, membership) # One row per cell: cell_label, original_label, new_label (NA if unmapped)
heatmap_mat <- mean_counts_by_cell_type(expression, cell_labels)
plot_heatmap(heatmap_mat, transform)
write_output_reports(cell_labels)

