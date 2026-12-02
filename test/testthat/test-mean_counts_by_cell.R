test_that("each mapped cell gets the mean of its counts across all genes", {
  means <- mean_counts_by_cell(toy_expression(), toy_cell_labels())
  expect_equal(means, toy_cell_means())
})

test_that("unmapped cells are dropped", {
  means <- mean_counts_by_cell(toy_expression(), toy_cell_labels())
  expect_false("c6" %in% means$cell_label)
  expect_equal(nrow(means), 5)
})

test_that("cells are matched to labels by cell_label, not by row order", {
  shuffled_labels <- toy_cell_labels()[c(6, 3, 1, 5, 2, 4), ]
  means <- mean_counts_by_cell(toy_expression(), shuffled_labels) %>% arrange(cell_label)
  expect_equal(means, toy_cell_means())
})

test_that("only the genes left in the matrix count toward the mean", {
  # After the expression filter removes GeneLow, c1 is (2+0+0)/3 and c3 is (12+30+0)/3
  filtered <- toy_expression() %>% select(-GeneLow)
  means <- mean_counts_by_cell(filtered, toy_cell_labels())
  expect_equal(means$mean_expression[means$cell_label == "c1"], 2 / 3)
  expect_equal(means$mean_expression[means$cell_label == "c3"], 14)
})
