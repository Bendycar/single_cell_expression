test_that("genes below the threshold are removed and genes at the threshold are kept", {
  local_run_dir()
  expect_output(filtered <- filter_low_expression(toy_expression(), 10), "1 genes removed")

  # GeneLow totals 9 (< 10) so it goes; GeneEdge totals exactly 10 so it stays
  expect_equal(colnames(filtered), c("cell_label", "GeneA", "GeneB", "GeneEdge"))
  expect_equal(nrow(filtered), 6)
  expect_equal(filtered$GeneA, toy_expression()$GeneA)
})

test_that("removed genes are written to results/removed_by_expression_filter.txt", {
  local_run_dir()
  expect_output(filter_low_expression(toy_expression(), 10))
  expect_equal(readLines("results/removed_by_expression_filter.txt"), "GeneLow")
})

test_that("min_expression changes the threshold", {
  local_run_dir()
  # Threshold 11 also removes GeneEdge (total 10); threshold 0 removes nothing
  expect_output(filtered <- filter_low_expression(toy_expression(), 11), "2 genes removed")
  expect_equal(colnames(filtered), c("cell_label", "GeneA", "GeneB"))

  expect_output(filtered <- filter_low_expression(toy_expression(), 0), "0 genes removed")
  expect_equal(colnames(filtered), colnames(toy_expression()))
  expect_length(readLines("results/removed_by_expression_filter.txt"), 0)
})
