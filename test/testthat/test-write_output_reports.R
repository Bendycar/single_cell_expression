test_that("the exclusion report counts unmapped cells as a percent of all cells", {
  local_run_dir()
  write_output_reports(toy_cell_labels())

  excluded <- read_quiet("results/excluded_subclasses_report.csv")
  expect_equal(colnames(excluded), c("original_label", "n_excluded", "pct_of_total"))
  expect_equal(excluded$original_label, "318 Astro-NT NN")
  expect_equal(excluded$n_excluded, 1)
  expect_equal(excluded$pct_of_total, 16.67) # 1 of 6 cells, rounded to 2 places
})

test_that("the subclass breakdown counts every cell, mapped or not", {
  local_run_dir()
  write_output_reports(toy_cell_labels())

  breakdown <- read_quiet("results/subclass_breakdown.csv") %>% arrange(original_label)
  expect_equal(colnames(breakdown), c("original_label", "cell_count", "pct_of_total"))
  expect_equal(breakdown$original_label,
               c("313 CBX Purkinje Gaba", "314 CB Granule Glut", "318 Astro-NT NN", "327 Oligo NN"))
  expect_equal(breakdown$cell_count, c(1, 2, 1, 2))
  expect_equal(breakdown$pct_of_total, c(16.67, 33.33, 16.67, 33.33))
  expect_equal(sum(breakdown$cell_count), 6)
})

test_that("the subclass breakdown is sorted from most to fewest cells", {
  local_run_dir()
  write_output_reports(toy_cell_labels())

  breakdown <- read_quiet("results/subclass_breakdown.csv")
  expect_false(is.unsorted(rev(breakdown$cell_count)))
})
