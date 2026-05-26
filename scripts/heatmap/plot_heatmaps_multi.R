#!/usr/bin/env R
library(tidyverse)
library(pheatmap)
library(viridis)

# Multi-input version: rows are gene lists, columns are Kozareva cell types.
# Each cell is the mean per-cell expression of all genes in that list, averaged across cells of each type.

transform <- commandArgs(trailingOnly = TRUE)[1]
data_dir <- commandArgs(trailingOnly = TRUE)[2] # Directory containing the original gene list files

# The python script creates a set of subdirectories for each input list, each with its own pre-subsetted expression matrix
gene_list_subdirectories <- list.dirs(data_dir, full.names = TRUE, recursive = FALSE)

# All subdirs share identical metadata, can just grab one at random
# The cells in our reference dataset are determined by the region of interest (cerebellum vs diencephalon)
# It has nothing to do with the genes in our query, which vary by input list 
metadata <- read_csv(file.path(gene_list_subdirectories[1], "data", "metadata.csv")) # Metadata information directly from allen api -- contains many superfluous columns

# Build Allen subclass -> Kozareva label lookup
# Need to recreate this in the shared pipelines directory then change path here
kozareva_map <- read_csv("/network/rit/lab/shorrock_lab/BCarr/allen_brain/map_cells/kozareva/kozareva_vs_allen_summary.csv") %>%
  select(allen_subclass = top_allen_subclass, kozareva_label)

# Deep cerebellar nuclei subclasses don't appear in the Kozareva dataset, so
# hand-label them instead of dropping.
kozareva_map <- bind_rows(
  kozareva_map,
  tibble(
    allen_subclass = c("295 CBN Dmbx1 Gaba", "250 CBN Neurod2 Pvalb Glut"),
    kozareva_label = c("DCN Gabaergic", "DCN Glutaminergic")
  )
)

cell_map <- metadata %>%
  select(cell_label, subclass) %>%
  left_join(kozareva_map, by = c("subclass" = "allen_subclass")) %>%
  filter(!is.na(kozareva_label))

total_cells <- nrow(metadata)
exclusion_report <- metadata %>%
  select(cell_label, subclass) %>%
  left_join(kozareva_map, by = c("subclass" = "allen_subclass")) %>%
  filter(is.na(kozareva_label)) %>%
  count(subclass, name = "n_excluded") %>%
  mutate(pct_of_total = round(100 * n_excluded / total_cells, 2)) %>%
  arrange(desc(n_excluded))
write_csv(exclusion_report, "./results/excluded_subclasses_report.csv")

# For each input list subdirectory: read its pre-subsetted expression matrix,
# compute per-cell mean expression across all genes, then average by Kozareva cell type.
build_row <- function(gene_list_subdir) {
  expression <- read_csv(file.path(gene_list_subdir, "data", "expression_matrix_raw_subset.csv"), show_col_types = FALSE)
  list_name <- basename(gene_list_subdir) # Should match the file basename, i.e 'Cerebellum_8wks' 
  # Users should be sure to name input files nicely

  cell_means <- rowMeans(select(expression, -cell_label)) # Mean expression across all genes in this list, per cell

  data.frame(cell_label = expression$cell_label, mean_expression = cell_means) %>%
    inner_join(cell_map %>% select(cell_label, kozareva_label), by = "cell_label") %>%
    group_by(kozareva_label) %>%
    summarise(mean_expr = mean(mean_expression), .groups = "drop") %>% # This produces mean of all cells within each cell type 
    mutate(list_name = list_name)
}

heatmap_df <- map_dfr(gene_list_subdirectories, build_row)

if (transform == "log") {
  heatmap_mat <- heatmap_df %>%
    select(list_name, kozareva_label, mean_expr) %>%
    pivot_wider(names_from = kozareva_label, values_from = mean_expr) %>%
    column_to_rownames("list_name") %>%
    as.matrix() %>%
    log1p()
  legend <- "Mean Expression, natural log"

} else if (transform == "percent") {
  heatmap_mat <- heatmap_df %>%
    select(list_name, kozareva_label, mean_expr) %>%
    pivot_wider(names_from = kozareva_label, values_from = mean_expr) %>%
    column_to_rownames("list_name") %>%
    as.matrix()
  heatmap_mat <- heatmap_mat / rowSums(heatmap_mat) * 100
  legend <- "% of transcripts"
  # This gives percent of each gene list's total transcripts that are in each cell type

} else {
  heatmap_mat <- heatmap_df %>%
    select(list_name, kozareva_label, mean_expr) %>%
    pivot_wider(names_from = kozareva_label, values_from = mean_expr) %>%
    column_to_rownames("list_name") %>%
    as.matrix()
  legend <- "Mean Expression, raw counts"
}

fig <- pheatmap(
  heatmap_mat,
  color = viridis(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE, # Can always turn this off if needed
  legend_labels = legend,
  filename = "./figures/heatmap.pdf",
  width = 12,
  show_rownames = TRUE, # Row names are meaningful gene list names (unlike single script where rows are individual genes)
  angle_col = 45,
  height = 6
)
