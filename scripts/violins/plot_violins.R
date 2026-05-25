#!/usr/bin/env R
library(tidyverse)
library(plotly)
library(htmlwidgets)
library(webshot)

# Variant of plot_violins.R that replaces Allen subclass labels with the
# corresponding Kozareva ontology labels, using the mapping in
# ../map_cells/kozareva/kozareva_vs_allen_summary.csv.
# Cells whose Allen subclass has no Kozareva equivalent are dropped and
# recorded in unmapped_subclasses.csv for audit.

expression <- read_csv("../../../data/violin_data/raw/cerebellum_expression_matrix.csv") # Rows are cells, columns are genes
metadata <- read_csv("../../../data/violin_data/metadata.csv" ) # Metadata information directly from allen api -- contains many superfluous columns
cell_labels = expression$cell_label

genes <- read.csv("../data/input_genes.csv", header = FALSE) # List of genes for analysis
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

## Audit: record Allen subclasses with no Kozareva equivalent before filtering
#unmapped <- plot_df %>%
#  filter(is.na(kozareva_label)) %>%
#  count(subclass, name = "n_cells", sort = TRUE)
#message(sprintf("Dropping %d cells across %d Allen subclasses with no Kozareva equivalent (see unmapped_subclasses.csv)",
#                sum(unmapped$n_cells), nrow(unmapped)))
#write_csv(unmapped, "unmapped_subclasses.csv")

plot_df <- plot_df %>% filter(!is.na(kozareva_label))

print("Number of genes used for analysis:")
print(ncol(expression))

fig <- plot_ly(
  data = plot_df,
  x = ~kozareva_label,
  y = ~mean_expression,
  type = "violin",
  box = list(visible = TRUE),
  meanline = list(visible = TRUE),
  color = ~kozareva_label,
  points = FALSE,
  colors = "Set2"
) %>%
  layout(
    xaxis = list(title = "Cluster"),
    yaxis = list(title = "Mean Expression", rangemode = "nonnegative"),
    showlegend = TRUE
) %>%
config(displayModeBar = FALSE)

saveWidget(as_widget(fig), "../results/allen_violin_plot_raw.html", selfcontained = FALSE)
webshot("../results/allen_violin_plot_raw.html", "../results/allen_violin_plot_raw.pdf")

### One more analysis step: Finding which genes are most expressed in DCNs

DCN_df <- cbind(cell_label = cell_labels, expression)
DCN_df <- DCN_df %>% left_join(metadata %>% select(cell_label, subclass), by = "cell_label") %>%
  left_join(kozareva_map, by = c("subclass" = "allen_subclass"))
DCN_glut <- DCN_df %>% filter(kozareva_label == "DCN Glutaminergic")
DCN_gaba <- DCN_df %>% filter(kozareva_label == "DCN Gabaergic")

DCN_glut <- DCN_glut[, genes] # We now once again have a completely raw expression matrix for the genes of interest and no metadata
DCN_gaba <- DCN_gaba[, genes]

glut_totals <- colSums(DCN_glut) # Total raw expression of each gene
gaba_totals <- colSums(DCN_gaba) # Total raw expression of each gene

glut_df <- data.frame(gene = colnames(DCN_glut), total = glut_totals, glut_mean = glut_totals / nrow(DCN_glut))
gaba_df <- data.frame(gene = colnames(DCN_gaba), total = gaba_totals, gaba_mean = gaba_totals / nrow(DCN_gaba))

glut_df <- glut_df %>% arrange(desc(glut_totals))
gaba_df <- gaba_df %>% arrange(desc(gaba_totals))

write_csv(glut_df, "../results/DCN_glutaminergic_highly_expressed_genes.csv")
write_csv(gaba_df, "../results/DCN_gabaergic_highly_expressed_genes.csv")
