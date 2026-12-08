test_that("raw returns the means unchanged", {
  expect_identical(transform_heatmap_matrix(toy_means(), "raw"), toy_means())
})

test_that("normalized returns the means unchanged", {
  expect_identical(transform_heatmap_matrix(toy_means(), "normalized"), toy_means())
})

test_that("log is log1p of the means", {
  logged <- transform_heatmap_matrix(toy_means(), "log")
  expect_equal(logged["GeneA", "Granule"], log(1 + 3))
  expect_equal(logged["GeneB", "Granule"], 0) # log1p(0) = 0
  expect_equal(logged, log1p(toy_means()))
})

test_that("percent is each gene's mean as a share of its total across cell types", {
  pct <- transform_heatmap_matrix(toy_means(), "percent")

  # GeneA: 3, 12, 1 out of 16  ->  18.75%, 75%, 6.25%
  expect_equal(unname(pct["GeneA", c("Granule", "Purkinje", "ODC")]), c(18.75, 75, 6.25))
  # GeneB is only in Purkinje, GeneEdge only in ODC
  expect_equal(unname(pct["GeneB", c("Granule", "Purkinje", "ODC")]), c(0, 100, 0))
  expect_equal(unname(pct["GeneEdge", c("Granule", "Purkinje", "ODC")]), c(0, 0, 100))

  expect_equal(unname(rowSums(pct)), c(100, 100, 100))
  expect_equal(dimnames(pct), dimnames(toy_means()))
})
