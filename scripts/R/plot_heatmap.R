#!/usr/bin/env R
library(tidyverse)
library(pheatmap)
library(ComplexHeatmap)
library(viridis)
library(heatmaply)
source("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/common.R")

# Variant of the heatmap script that accepts a pre-subsetted expression matrix 
# Also rewritten to work with only one input file

min_expression <- 10 # TODO: Make this a command line argument
transform <- commandArgs(trailingOnly = TRUE)[1]
region <- commandArgs(trailingOnly = TRUE)[2]
species <- commandArgs(trailingOnly = TRUE)[3]
expression <- read_csv("./data/expression_matrix_raw_subset.csv") # Pre-subsetted in python script
metadata <- read_csv("./data/metadata.csv")

expression <- filter_low_expression(expression, min_expression)
membership <- get_membership_file(species)
lookup <- get_lookup_file(species, region)
cell_labels <- label_cells(metadata, species, lookup, membership) # One row per cell: cell_label, original_label, new_label (NA if unmapped)
mean_counts <- mean_counts_by_cell_type(expression, cell_labels) 
heatmap_mat <- transform_raw_mean_counts(mean_counts, transform)
plot_heatmap(heatmap_mat, transform)
write_output_reports(cell_labels)

