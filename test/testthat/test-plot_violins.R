# plot_violins uses plot_ly and saveWidget, which plot_violins.R loads
suppressPackageStartupMessages({
  library(plotly)
  library(htmlwidgets)
})

for (transform in c("raw", "log", "normalized")) {
  test_that(paste0("plot_violins writes the ", transform, " HTML and a CSV of the transformed data"), {
    local_run_dir()
    plot_violins(toy_cell_means(), transform) # plot_violins applies the transform itself

    expect_true(file.exists(paste0("figures/violin_", transform, ".html")))
    expect_true(dir.exists(paste0("figures/violin_", transform, "_files"))) # selfcontained = FALSE

    written <- read_quiet(paste0("results/violin_data_", transform, ".csv"))
    expect_equal(colnames(written), c("cell_label", "mean_expression", "new_label"))
    expect_equal(as.data.frame(written), transform_violin_matrix(toy_cell_means(), transform))
  })
}

test_that("plot_violins rejects percent", {
  local_run_dir()
  expect_error(plot_violins(toy_cell_means(), "percent"), "Only 'log', 'raw' or 'normalized'")
})
