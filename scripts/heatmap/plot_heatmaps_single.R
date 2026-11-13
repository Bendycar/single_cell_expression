#!/usr/bin/env R
library(tidyverse)
library(pheatmap)
library(ComplexHeatmap)
library(viridis)
library(heatmaply)

# Variant of the heatmap script that accepts a pre-subsetted expression matrix 
# Also rewritten to work with only one input file

min_expression <- 10 # Minimum number of transcripts across all cell for a gene to be included in the heatmap
transform <- commandArgs(trailingOnly = TRUE)[1]
region <- commandArgs(trailingOnly = TRUE)[2]
species <- commandArgs(trailingOnly = TRUE)[3]
if (is.na(species)) species <- "mouse" # Default to mouse so existing 2-arg (mouse) invocations are unaffected
expression <- read_csv("./data/expression_matrix_raw_subset.csv") # Pre-subsetted
metadata <- read_csv("./data/metadata.csv") # Metadata information directly from allen api -- contains many superfluous columns
# Build cell_label -> new_label mapping. Mouse metadata carries `subclass` directly; human
# metadata carries only `cluster_alias`, which must be translated through the cluster taxonomy
# (cluster_alias -> cluster name -> our label).

# Remove genes with ultra-low expression (default: less than 10 transcripts across all cells)
# The idea here is to remove noise in the form of genes with functionally zero expression such as lncRNAs that are included due to misaligned reads
initial_genes <- colnames(expression)
expression <- expression %>%
	select(cell_label, where(~ is.numeric(.) && sum(.) >= min_expression))
final_genes <- colnames(expression)
removed_genes <- setdiff(initial_genes, final_genes)
removed_by_expression_filter <- length(removed_genes)
cat(paste(removed_by_expression_filter, "genes removed by low expression filter", "\n", sep = " "))
writeLines(removed_genes, "./results/removed_by_expression_filter.txt")

if (species == "human") {
cluster_map <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/cerebellum/cerebellum_human_cluster_lookup.csv")
membership <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/abc_atlas/metadata/WHB-taxonomy/20240330/cluster_to_cluster_annotation_membership.csv") %>%
  filter(cluster_annotation_term_set_name == "cluster") %>%
  select(cluster_alias, cluster_name = cluster_annotation_term_name) %>%
  distinct()

annotated <- metadata %>%
  select(cell_label, cluster_alias) %>%
  left_join(membership, by = "cluster_alias") %>%   # cluster_alias -> cluster name
  left_join(cluster_map, by = "cluster_name")       # cluster name -> our label

cell_map <- annotated %>%
  filter(!is.na(new_label))

total_cells <- nrow(metadata)
exclusion_report <- annotated %>%
  filter(is.na(new_label)) %>%
  count(cluster_name, name = "n_excluded") %>%
  mutate(pct_of_total = round(100 * n_excluded / total_cells, 2)) %>%
  arrange(desc(n_excluded))
write_csv(exclusion_report, "./results/excluded_subclasses_report.csv")

} else {
# Build Allen subclass -> Kozareva label lookup
if (region == "cb") {
subclass_map <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/cerebellum/cerebellum_subclass_lookup.csv") %>%
  select(allen_subclass, new_label)
} else if (region == "dien") {
subclass_map <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/diencephalon/diencephalon_subclass_lookup.csv") %>%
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
}

heatmap_df <- expression %>%
  inner_join(cell_map %>% select(cell_label, new_label), by = "cell_label") %>%
  group_by(new_label) %>%
  summarise(across(-cell_label, mean)) %>%
  pivot_longer(-new_label, names_to = "gene", values_to = "mean_expr")

heatmap_colors <- c(colorRampPalette(c("white", "lightblue"))(30),
                    colorRampPalette(c("lightblue", "red"))(70))

if (transform == "log") {
	heatmap_mat <- heatmap_df %>%
  	select(gene, new_label, mean_expr) %>%
  	pivot_wider(names_from = new_label, values_from = mean_expr) %>%
  	column_to_rownames("gene") %>%
  	as.matrix() %>%
	log1p()
legend <- "Mean Expression, natural log"
file_name <- "./figures/heatmap_log.pdf"
html_file <- "./figures/heatmap_log.html"
heatmap_file <- "./results/heatmap_data_log.csv"
color_breaks <- NA
legend_breaks <- NA
legend_labels <- NA

} else if (transform == "percent") {
	heatmap_mat <- heatmap_df %>%
  	select(gene, new_label, mean_expr) %>%
  	pivot_wider(names_from = new_label, values_from = mean_expr) %>%
  	column_to_rownames("gene") %>%
  	as.matrix()
heatmap_mat <- heatmap_mat / rowSums(heatmap_mat) * 100
legend <- "Relative mean expression (%)" # Each gene's per-cell-type mean, as a % of its total across cell types
file_name <- "./figures/heatmap_percent.pdf"
html_file <- "./figures/heatmap_percent.html"
heatmap_file <- "./results/heatmap_data_percent.csv"
color_breaks <- seq(0, 100, length.out = length(heatmap_colors) + 1)
legend_breaks <- c(0, 20, 40, 60, 80, 100)
legend_labels <- as.character(legend_breaks)

} else {
	heatmap_mat <- heatmap_df %>%
  	select(gene, new_label, mean_expr) %>%
  	pivot_wider(names_from = new_label, values_from = mean_expr) %>%
  	column_to_rownames("gene") %>%
  	as.matrix()
legend <- "Mean Expression, raw counts"
file_name <- "./figures/heatmap_raw.pdf"
html_file <- "./figures/heatmap_raw.html"
heatmap_file <- "./results/heatmap_data_raw.csv"
color_breaks <- NA
legend_breaks <- NA
legend_labels <- NA
}

write_csv(as.data.frame(heatmap_mat) %>% rownames_to_column("gene"), heatmap_file)

fig <- ComplexHeatmap::pheatmap(
  heatmap_mat,
  fontsize = 14,
  color = heatmap_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE, # Can always turn this off if needed
  breaks = color_breaks,
  legend_breaks = legend_breaks,
  legend_labels = legend_labels,
  heatmap_legend_param = list(title = legend),
  show_rownames = FALSE,
  angle_col = "45"
)
pdf(file_name, width = 12, height = 6)
ComplexHeatmap::draw(fig)
dev.off()

heatmaply(
  heatmap_mat,
  colors = heatmap_colors,
  dendrogram = "both",
  xlab = "Cell Type",
  ylab = "Gene",
  main = legend,
  file = html_file
)

### DCN expression check: finding which genes are most highly expressed in each DCN subtype
### Mouse only -- the human atlas has no DCN annotation, so these labels never appear and the block would divide by zero
if (species == "mouse") {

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

}

### Cell-type report: Like the exclusion report, but including ALL cell types, not just those missed in the mapping
if (species == "human") {
subclass_report <- annotated %>%
  count(cluster_name, name = "cell_count") %>%
  mutate(pct_of_total = round(100 * cell_count / total_cells, 2)) %>%
  arrange(desc(cell_count))
write_csv(subclass_report, "./results/subclass_breakdown.csv")
} else {
subclass_report <- metadata %>%
  select(cell_label, subclass) %>%
  left_join(subclass_map, by = c("subclass" = "allen_subclass")) %>%
  count(subclass, name = "cell_count") %>%
  mutate(pct_of_total = round(100 * cell_count / total_cells, 2)) %>%
  arrange(desc(cell_count))
write_csv(subclass_report, "./results/subclass_breakdown.csv")
}
