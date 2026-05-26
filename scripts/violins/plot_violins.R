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

expression <- read_csv("./data/expression_matrix_raw_subset.csv") # Pre-subsetted, rows are cells, columns are genes
metadata <- read_csv("./data/metadata.csv") # Metadata information directly from allen api -- contains many superfluous columns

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

print("Number of genes used for analysis:")
print(ncol(expression) - 1) # Subtract 1 to exclude the cell_label column

cell_means <- rowMeans(select(expression, -cell_label)) # Mean expression across all genes in this list, per cell

plot_df <- data.frame(cell_label = expression$cell_label, mean_expression = cell_means) %>%
  inner_join(cell_map %>% select(cell_label, kozareva_label), by = "cell_label")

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

saveWidget(as_widget(fig), "./figures/violin_plot.html", selfcontained = FALSE)
webshot("./figures/violin_plot.html", "./figures/violin_plot.pdf")

### DCN expression check: finding which genes are most highly expressed in each DCN subtype

DCN_df <- expression %>%
  inner_join(cell_map %>% select(cell_label, kozareva_label), by = "cell_label")

DCN_glut <- DCN_df %>% filter(kozareva_label == "DCN Glutaminergic") %>% select(-cell_label, -kozareva_label)
DCN_gaba <- DCN_df %>% filter(kozareva_label == "DCN Gabaergic") %>% select(-cell_label, -kozareva_label)

glut_totals <- colSums(DCN_glut)
gaba_totals <- colSums(DCN_gaba)

glut_df <- data.frame(gene = names(glut_totals), total = glut_totals, glut_mean = glut_totals / nrow(DCN_glut)) %>% arrange(desc(total))
gaba_df <- data.frame(gene = names(gaba_totals), total = gaba_totals, gaba_mean = gaba_totals / nrow(DCN_gaba)) %>% arrange(desc(total))

write_csv(glut_df, "./results/DCN_glutaminergic_highly_expressed_genes.csv")
write_csv(gaba_df, "./results/DCN_gabaergic_highly_expressed_genes.csv")
