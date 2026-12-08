
filter_low_expression <- function(expression_matrix, min_expression = 10) {
  # Remove genes with ultra-low expression (default: less than 10 transcripts across all cells)
  # The idea here is to remove noise in the form of genes with functionally zero expression such as lncRNAs that are included due to misaligned reads
  initial_genes <- colnames(expression_matrix)
  expression_matrix <- expression_matrix %>%
    select(cell_label, where(~ is.numeric(.) && sum(.) >= min_expression)) # Select only genes where the sum across cells is greater than the minimum expression value
  final_genes <- colnames(expression_matrix)
  removed_genes <- setdiff(initial_genes, final_genes)
  removed_by_expression_filter <- length(removed_genes)
  cat(paste(removed_by_expression_filter, "genes removed by low expression filter ( total counts <", min_expression, ")", "\n", sep = " "))
  writeLines(removed_genes, "./results/removed_by_expression_filter.txt") # Another output report, might consolidate later
  expression_matrix # Returning the filtered matrix
}


label_cells <- function(metadata, species, lookup, membership = NULL) {
  # Translates the Allen Institute's cell types to the labels we prefer
  # Human cells require a roundabout process from cluster_alias to cluster_name to our label
  if (species == "human") {
    cluster_names <- membership %>%
      filter(cluster_annotation_term_set_name == "cluster") %>%
      select(cluster_alias, original_label = cluster_annotation_term_name) %>%
      distinct()
    cells <- metadata %>%
      select(cell_label, cluster_alias) %>%
      left_join(cluster_names, by = "cluster_alias") %>% # cluster_alias -> cluster name
      select(cell_label, original_label)
    lookup <- lookup %>% select(original_label = cluster_name, new_label)
  } else {
    # Mouse data can directly use the lookup table that we constructed earlier using Kozareva's labels
    cells <- metadata %>% select(cell_label, original_label = subclass)
    lookup <- lookup %>% select(original_label = allen_subclass, new_label)
  }
  cells %>% left_join(lookup, by = "original_label") # original label -> our label
}


mean_counts_by_cell_type <- function(expression_matrix, cell_labels) {
  # Mean raw counts of each gene within each cell type
  # Returns a gene x cell type matrix (rows = genes, columns = cell types)
  # This generates the heatmap dataframe
  cell_labels <- cell_labels %>% 
    filter(!is.na(new_label))
  expression_matrix %>%
    inner_join(cell_labels %>% select(cell_label, new_label), by = "cell_label") %>%
    group_by(new_label) %>%
    summarise(across(-cell_label, mean)) %>%
    pivot_longer(-new_label, names_to = "gene", values_to = "mean_expr") %>%
    pivot_wider(names_from = new_label, values_from = mean_expr) %>%
    column_to_rownames("gene") %>%
    as.matrix()
}

transform_heatmap_matrix <- function(mean_counts, transform) {
  # Apply the given transformation to the gene x cell type matrix
  if (transform == "log") {
    heatmap_mat <- log1p(mean_counts)
    
  } else if (transform == "percent") {
    heatmap_mat <- mean_counts / rowSums(mean_counts) * 100
    
  } else {
    heatmap_mat <- mean_counts
  }
  heatmap_mat # Return
}


plot_heatmap <- function(heatmap_mat, transform) {
  heatmap_colors <- c(colorRampPalette(c("white", "lightblue"))(30),
                      colorRampPalette(c("lightblue", "red"))(70))
  
  heatmap_mat <- transform_heatmap_matrix(heatmap_mat, transform)
  if (transform == "log") {
    legend <- "Mean Expression, natural log"
    file_name <- "./figures/heatmap_log.pdf"
    html_file <- "./figures/heatmap_log.html"
    heatmap_file <- "./results/heatmap_data_log.csv"
    color_breaks <- NA
    legend_breaks <- NA
    legend_labels <- NA
    
  } else if (transform == "percent") {
    legend <- "Relative mean expression (%)" # Each gene's per-cell-type mean, as a % of its total across cell types
    file_name <- "./figures/heatmap_percent.pdf"
    html_file <- "./figures/heatmap_percent.html"
    heatmap_file <- "./results/heatmap_data_percent.csv"
    color_breaks <- seq(0, 100, length.out = length(heatmap_colors) + 1)
    legend_breaks <- c(0, 20, 40, 60, 80, 100)
    legend_labels <- as.character(legend_breaks)
    
  } else if (transform == "normalized") {
    legend <- "Mean Expression, log2(CPM+1)"
    file_name <- "./figures/heatmap_normalized.pdf"
    html_file <- "./figures/heatmap_normalized.html"
    heatmap_file <- "./results/heatmap_data_normalized.csv"
    color_breaks <- NA
    legend_breaks <- NA
    legend_labels <- NA

  } else {
    legend <- "Mean Expression, raw counts"
    file_name <- "./figures/heatmap_raw.pdf"
    html_file <- "./figures/heatmap_raw.html"
    heatmap_file <- "./results/heatmap_data_raw.csv"
    color_breaks <- NA
    legend_breaks <- NA
    legend_labels <- NA
  }
  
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
  write_csv(as.data.frame(heatmap_mat) %>% rownames_to_column("gene"), heatmap_file)
  # Move this to the report writer? No, too annoying -- you'd have to repeat all the logic for the transform and pass two extra arguments
  
  
  
  # I will revisit this later, but I don't think I actually want heatmaply
  # If so, I need to delete html_file and library(heatmaply) and library(viridis)
  #heatmaply(
  #  heatmap_mat,
  #  colors = heatmap_colors,
  #  dendrogram = "both",
  #  xlab = "Cell Type",
  #  ylab = "Gene",
  #  main = legend,
  #  file = html_file
  #)
}


write_output_reports <- function(cell_labels) {
  total_cells <- nrow(cell_labels)
  subclass_report <- cell_labels %>%
    count(original_label, name = "cell_count") %>%
    mutate(pct_of_total = round(100 * cell_count / total_cells, 2)) %>%
    arrange(desc(cell_count))
  
  exclusion_report <- cell_labels %>%
    filter(is.na(new_label)) %>%
    count(original_label, name = "n_excluded") %>%
    mutate(pct_of_total = round(100 * n_excluded / total_cells, 2)) %>%
    arrange(desc(n_excluded))

  exclusion_total <- tibble(
    original_label = "Total",
    n_excluded = sum(exclusion_report$n_excluded),
    pct_of_total = round(100 * sum(exclusion_report$n_excluded) / total_cells, 2)
  )
  exclusion_report <- bind_rows(exclusion_report, exclusion_total)

  write_csv(exclusion_report, "./results/excluded_subclasses_report.csv")
  write_csv(subclass_report, "./results/subclass_breakdown.csv")
  
}

get_membership_file <- function(species, membership_path = "/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/abc_atlas/metadata/WHB-taxonomy/20240330/cluster_to_cluster_annotation_membership.csv") {
  if (species == "human") {
    membership <- read_csv(membership_path)
  } else {
    membership <- NULL # Only needed for human
  }
  membership
}

get_lookup_file <- function(species, region) {
  if (species == "human") {
    lookup <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/lookup_tables/cerebellum_human_cluster_lookup.csv")
  } else {
    if (region == "cb") {
      lookup <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/lookup_tables/cerebellum_subclass_lookup_mouse.csv")
    } else if (region == "dien") {
      lookup <- read_csv("/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/lookup_tables/diencephalon_subclass_lookup_mouse.csv")
    }
  }
  lookup
}

mean_counts_by_cell <- function(expression_matrix, cell_labels) {
  # Mean raw counts of all genes in the input list for each cell
  # Returns a dataframe with columns cell_label, new_label (our custom cell types), mean_expression
  # This gives the violin plot dataframe
  cell_labels <- cell_labels %>% 
    filter(!is.na(new_label)) %>%
    select(cell_label, new_label)

  cell_means <- expression_matrix %>% 
    select(-cell_label) %>%
    rowMeans() # Mean expression across all genes in this list, per cell

  means_df <- data.frame(cell_label = expression_matrix$cell_label, mean_expression = cell_means) %>%
    inner_join(cell_labels, by = "cell_label")

  means_df
}

transform_violin_matrix <- function(violin_mat, transform) {
  if (transform == "log") {
    violin_mat <- violin_mat %>% 
      mutate(mean_expression = log1p(mean_expression))
  } else if (transform == "percent") {
    stop("Only 'log', 'raw' or 'normalized' are valid transformations")
    
  } else {
    violin_mat <- violin_mat
  }
  violin_mat # Return
}

plot_violins <- function(violin_mat, transform) {
  violin_mat <- transform_violin_matrix(violin_mat, transform)
  if (transform == "log") {
    yaxis_label <- "Mean Expression, natural log"
    html_file <- "./figures/violin_log.html"
    violin_file <- "./results/violin_data_log.csv"
  } else if (transform == "percent") {
    stop("Only 'log', 'raw' or 'normalized' are valid transformations")
  } else if (transform == "normalized") {
    yaxis_label <- "Mean Expression, log2(CPM+1)"
    html_file <- "./figures/violin_normalized.html"
    violin_file <- "./results/violin_data_normalized.csv"
  } else {
    yaxis_label <- "Mean Expression, raw counts"
    html_file <- "./figures/violin_raw.html"
    violin_file <- "./results/violin_data_raw.csv"
  }

  fig <- plot_ly(
    data = violin_mat,
    x = ~new_label,
    y = ~mean_expression,
    type = "violin",
    box = list(visible = TRUE),
    meanline = list(visible = TRUE),
    color = ~new_label,
    points = FALSE,
    colors = "Set2"
  ) %>%
    layout(
      xaxis = list(title = "Cell Type"),
      yaxis = list(title = yaxis_label, rangemode = "nonnegative"),
      showlegend = TRUE
    ) %>%
    config(displayModeBar = FALSE)

  write_csv(violin_mat, violin_file)
  saveWidget(as_widget(fig), html_file, selfcontained = FALSE)
}

