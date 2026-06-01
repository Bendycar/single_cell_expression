#!/usr/bin/env R
library(tidyverse)
library(pheatmap)
library(viridis)

# Variant of the heatmap script that accepts a pre-subsetted expression matrix 
# Also rewritten to work with only one input file

transform <- commandArgs(trailingOnly = TRUE)[1]
region <- commandArgs(trailingOnly = TRUE)[2]
expression <- read_csv("./data/expression_matrix_raw_subset.csv") # Pre-subsetted
metadata <- read_csv("./data/metadata.csv") # Metadata information directly from allen api -- contains many superfluous columns
# Build Allen subclass -> Kozareva label lookup
if (region == "cb") {
subclass_map <- read_csv("../../data/cerebellum/cerebellum_subclass_lookup.csv") %>%
  select(allen_subclass, new_label)
} else if (region == "dien") {
subclass_map <- read_csv("../../data/diencephalon/diencephalon_subclass_lookup.csv") %>%
  select(allen_subclass, new_label)
}


cell_map <- metadata %>%
  select(cell_label, subclass) %>%
  left_join(subclass_map, by = c("subclass" = "allen_subclass")) %>%
  filter(!is.na(new_label))

total_cells <- nrow(metadata)
exclusion_report <- metadata %>%
  select(cell_label, subclass) %>%
  left_join(subclass_map, by = c("subclass" = "allen_subclass")) %>%
  filter(is.na(new_label)) %>%
  count(subclass, name = "n_excluded") %>%
  mutate(pct_of_total = round(100 * n_excluded / total_cells, 2)) %>%
  arrange(desc(n_excluded))
write_csv(exclusion_report, "./results/excluded_subclasses_report.csv")

heatmap_df <- expression %>%
  inner_join(cell_map %>% select(cell_label, new_label), by = "cell_label") %>%
  group_by(new_label) %>%
  summarise(across(-cell_label, mean)) %>%
  pivot_longer(-new_label, names_to = "gene", values_to = "mean_expr")

if (transform == "log") {
	heatmap_mat <- heatmap_df %>%
  	select(gene, new_label, mean_expr) %>%
  	pivot_wider(names_from = new_label, values_from = mean_expr) %>%
  	column_to_rownames("gene") %>%
  	as.matrix() %>%
	log1p()
legend <- "Mean Expression, natural log"
file_name <- "./figures/heatmap_log.pdf"

} else if (transform == "percent") {
	heatmap_mat <- heatmap_df %>%
  	select(gene, new_label, mean_expr) %>%
  	pivot_wider(names_from = new_label, values_from = mean_expr) %>%
  	column_to_rownames("gene") %>%
  	as.matrix() 
heatmap_mat <- heatmap_mat / rowSums(heatmap_mat) * 100
legend <- "% of transcripts"
file_name <- "./figures/heatmap_percent.pdf"
# Chat with Jacen: This gives percent of each gene's total transcripts that are in each cell type
# But I'm not sure if he wanted percent of each cell type's total transcripts that are from this gene

} else {
	heatmap_mat <- heatmap_df %>%
  	select(gene, new_label, mean_expr) %>%
  	pivot_wider(names_from = new_label, values_from = mean_expr) %>%
  	column_to_rownames("gene") %>%
  	as.matrix()
legend <- "Mean Expression, raw counts"
file_name <- "./figures/heatmap_raw.pdf"
}

fig <- pheatmap(
  heatmap_mat,
  color = viridis(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE, # Can always turn this off if needed
  legend_labels = legend,
  filename = file_name,
  width = 12,
  show_rownames = FALSE,
  angle_col = 45,
  height = 6
)

### DCN expression check: finding which genes are most highly expressed in each DCN subtype

DCN_df <- expression %>%
  inner_join(cell_map %>% select(cell_label, new_label), by = "cell_label")

DCN_glut <- DCN_df %>% filter(new_label == "DCN Glutaminergic") %>% select(-cell_label, -new_label)
DCN_gaba <- DCN_df %>% filter(new_label == "DCN Gabaergic") %>% select(-cell_label, -new_label)

glut_totals <- colSums(DCN_glut)
gaba_totals <- colSums(DCN_gaba)

glut_df <- data.frame(gene = names(glut_totals), total = glut_totals, glut_mean = glut_totals / nrow(DCN_glut)) %>% arrange(desc(total))
gaba_df <- data.frame(gene = names(gaba_totals), total = gaba_totals, gaba_mean = gaba_totals / nrow(DCN_gaba)) %>% arrange(desc(total))

write_csv(glut_df, "./results/DCN_glutaminergic_highly_expressed_genes.csv")
write_csv(gaba_df, "./results/DCN_gabaergic_highly_expressed_genes.csv")

### Cell-type report: Like the exclusion report, but including ALL cell types, not just those missed in the Kozareva mapping
subclass_report <- metadata %>%
  select(cell_label, subclass) %>%
  left_join(subclass_map, by = c("subclass" = "allen_subclass")) %>%
  count(subclass, name = "cell_count") %>%
  mutate(pct_of_total = round(100 * cell_count / total_cells, 2)) %>%
  arrange(desc(cell_count))
write_csv(subclass_report, "./results/subclass_breakdown.csv")
