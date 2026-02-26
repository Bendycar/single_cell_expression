#!/usr/bin/env R
library(tidyverse)
library(plotly)
library(htmlwidgets)
library(Seurat)
library(webshot)

expression <- Read10X(data.dir = "./subset", gene.column = 1)
column_means <- colMeans(expression)
metadata <- read.csv("./subset/metadata.tsv", sep = '\t')
metadata <- metadata[-1, ] # This just removes the second row, which is the data type of each column in a 10X metadata file
# Note that it is -1 even though R is 1-based because the first row (the header) has already been removed by read.csv
plot_df <- data.frame(NAME = expression@Dimnames[[2]], mean_expression = column_means) # NAME was chosen to match the metadata file so the left join works nicely
plot_df <- left_join(plot_df, (metadata %>% select(NAME,cluster))) # I changed this from select(1,8) to be more stable -- single cell datasets from a difference source may have different metadata columns

print("Number of genes used for analysis:")
print(nrow(expression))

fig <- plot_ly(
  data = plot_df,
  x = ~cluster,
  y = ~mean_expression,
  type = "violin",
  box = list(visible = TRUE),
  meanline = list(visible = TRUE),
  color = ~cluster,
  points = FALSE,
  colors = "Set2"
) %>%
  layout(
    #title = "Gene Expression",
    xaxis = list(title = "Cluster"),
    yaxis = list(title = "Mean Expression (log scale)", type = "log"),
    showlegend = TRUE
) %>%
config(displayModeBar = FALSE)

saveWidget(as_widget(fig), "violin_plot.html", selfcontained = FALSE)
webshot("violin_plot.html", "violin_plot.pdf")
