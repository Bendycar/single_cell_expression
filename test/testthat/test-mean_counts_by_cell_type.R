test_that("means are taken within each cell type, matching the hand calculation", {
  expression <- toy_expression() %>% select(-GeneLow) # as if already filtered
  means <- mean_counts_by_cell_type(expression, toy_cell_labels())

  expect_true(is.matrix(means))
  expect_same_matrix(means, toy_means())
})

test_that("unlabelled cells are left out of every mean", {
  expression <- toy_expression() %>% select(-GeneLow)
  means <- mean_counts_by_cell_type(expression, toy_cell_labels())

  # c6 (unmapped) has GeneB = 6; if it were included there would be an NA column or a non-zero value
  expect_false(anyNA(colnames(means)))
  expect_equal(unname(means["GeneB", c("Granule", "ODC")]), c(0, 0))
})

test_that("labelled cells missing from the expression matrix are ignored", {
  expression <- toy_expression() %>% select(-GeneLow) %>% filter(cell_label != "c2")
  means <- mean_counts_by_cell_type(expression, toy_cell_labels())

  # Granule now has only c1, so its GeneA mean is 2 rather than 3
  expect_equal(means["GeneA", "Granule"], 2)
})

test_that("a single gene still gives a gene x cell type matrix", {
  expression <- toy_expression() %>% select(cell_label, GeneA)
  means <- mean_counts_by_cell_type(expression, toy_cell_labels())

  expect_equal(dim(means), c(1, 3))
  expect_equal(rownames(means), "GeneA")
})
