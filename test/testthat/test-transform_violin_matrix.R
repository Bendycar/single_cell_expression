test_that("raw returns the per-cell means unchanged", {
  expect_identical(transform_violin_matrix(toy_cell_means(), "raw"), toy_cell_means())
})

test_that("normalized returns the per-cell means unchanged", {
  expect_identical(transform_violin_matrix(toy_cell_means(), "normalized"), toy_cell_means())
})

test_that("log is log1p of mean_expression and leaves the label columns alone", {
  logged <- transform_violin_matrix(toy_cell_means(), "log")
  expect_equal(logged$mean_expression[logged$cell_label == "c3"], log(1 + 10.75))
  expect_equal(logged$mean_expression, log1p(toy_cell_means()$mean_expression))
  expect_equal(logged$cell_label, toy_cell_means()$cell_label)
  expect_equal(logged$new_label, toy_cell_means()$new_label)
})

test_that("percent is rejected", {
  expect_error(transform_violin_matrix(toy_cell_means(), "percent"), "Only 'log', 'raw' or 'normalized'")
})
