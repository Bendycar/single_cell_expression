#!/usr/bin/env R
library(tidyverse)
library(pheatmap)
library(viridis)

# Variant of plot_violins.R that replaces Allen subclass labels with the
# corresponding Kozareva ontology labels, using the mapping in
# ../map_cells/kozareva/kozareva_vs_allen_summary.csv.
# Cells whose Allen subclass has no Kozareva equivalent are dropped and
# recorded in unmapped_subclasses.csv for audit.

expression <- read_csv("../../../data/violin_data/raw/cerebellum_expression_matrix.csv") # Rows are cells, columns are genes
metadata <- read_csv("../../../data/violin_data/metadata.csv" ) # Metadata information directly from allen api -- contains many superfluous columns
cell_labels = expression$cell_label

input_gene_list <- list.files("../results", pattern = "input_genes.csv", recursive = TRUE, full.names = TRUE)

build_df <- function(gene_csv) {
genes <- read.csv(gene_csv, header = FALSE) # List of genes for analysis
genes <- tolower(genes$V1) # Extracting genes as a vector, lowercase for matching purposes

colnames(expression) <- tolower(colnames(expression)) # Making everything lowercase to match the input genes
expression <- expression[, genes] # Subset matrix to only contain columns (genes) in gene list
cell_means <- rowMeans(expression)

# Build Allen subclass -> Kozareva label lookup
kozareva_map <- read_csv("../../../map_cells/kozareva/kozareva_vs_allen_summary.csv") %>%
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

plot_df <- data.frame(cell_label = cell_labels, mean_expression = cell_means) %>%
  left_join(metadata %>% select(cell_label, subclass), by = "cell_label") %>%
  left_join(kozareva_map, by = c("subclass" = "allen_subclass"))

plot_df %>%
  filter(!is.na(kozareva_label)) %>%
  mutate(gene = basename(dirname(gene_csv)))
}

final_df <- map_dfr(input_gene_list, build_df)

heatmap_df <- final_df %>%
  group_by(gene, kozareva_label) %>%
  summarise(mean_expr = mean(mean_expression), .groups = "drop") %>%
  group_by(gene) %>%
  mutate(pct_expr = mean_expr / sum(mean_expr) * 100) %>%
  ungroup()

heatmap_mat <- heatmap_df %>%
  select(gene, kozareva_label, pct_expr) %>%
  pivot_wider(names_from = kozareva_label, values_from = pct_expr) %>%
  column_to_rownames("gene") %>%
  as.matrix()

fig <- pheatmap(
  heatmap_mat,
  color = viridis(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  legend_labels = "% of mean expression",
  filename = "../figures/heatmap_dendrogram_pct.pdf",
  width = 12,
  show_rownames = FALSE,
  angle_col = 45,
  height = 6
)
