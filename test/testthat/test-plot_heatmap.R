for (transform in c("raw", "log", "percent", "normalized")) {
  test_that(paste0("plot_heatmap writes the ", transform, " PDF and a CSV of the transformed matrix"), {
    local_run_dir()
    plot_heatmap(toy_means(), transform) # plot_heatmap applies the transform itself

    expect_true(file.exists(paste0("figures/heatmap_", transform, ".pdf")))
    expect_gt(file.size(paste0("figures/heatmap_", transform, ".pdf")), 0)

    csv_path <- paste0("results/heatmap_data_", transform, ".csv")
    expect_equal(colnames(read_quiet(csv_path))[1], "gene")
    expect_same_matrix(csv_to_matrix(csv_path), transform_heatmap_matrix(toy_means(), transform))
  })
}
