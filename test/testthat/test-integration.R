# Integration tests: run the heatmap function chain end to end
#   filter_low_expression -> label_cells -> mean_counts_by_cell_type -> transform_raw_mean_counts
# using the real mouse lookup table from lookup_tables/.

real_mouse_lookup <- function() {
  read_quiet(file.path(repo_root, "lookup_tables", "cerebellum_subclass_lookup.csv"))
}

run_chain <- function(expression, metadata, lookup, transform, min_expression = 10) {
  expression <- filter_low_expression(expression, min_expression)
  cell_labels <- label_cells(metadata, "mouse", lookup)
  mean_counts <- mean_counts_by_cell_type(expression, cell_labels)
  transform_raw_mean_counts(mean_counts, transform)
}

# ---- Hand-checked run through the whole chain with the real lookup table ----
#
#   cell  subclass                     label      GeneA GeneB GeneLow
#   g1    314 CB Granule Glut          Granule      1     0     1
#   g2    314 CB Granule Glut          Granule      3     0     1
#   p1    313 CBX Purkinje Gaba        Purkinje     8    10     1
#   d1    295 CBN Dmbx1 Gaba           DCN          4     0     1
#   d2    250 CBN Neurod2 Pvalb Glut   DCN          0    10     1
#   x1    318 Astro-NT NN              (unmapped) 100     0     1
#   total                                         116    20     6   -> GeneLow is filtered out
#
#   Means:   GeneA  Granule 2, Purkinje 8, DCN 2  (x1's 100 is ignored)
#            GeneB  Granule 0, Purkinje 10, DCN 5
#   Percent: GeneA  2/12, 8/12, 2/12;  GeneB 0/15, 10/15, 5/15

hand_expression <- function() {
  tibble(
    cell_label = c("g1", "g2", "p1", "d1", "d2", "x1"),
    GeneA      = c(1, 3, 8, 4, 0, 100),
    GeneB      = c(0, 0, 10, 0, 10, 0),
    GeneLow    = c(1, 1, 1, 1, 1, 1)
  )
}

hand_metadata <- function() {
  tibble(
    cell_label = c("g1", "g2", "p1", "d1", "d2", "x1"),
    subclass   = c("314 CB Granule Glut", "314 CB Granule Glut", "313 CBX Purkinje Gaba",
                   "295 CBN Dmbx1 Gaba", "250 CBN Neurod2 Pvalb Glut", "318 Astro-NT NN")
  )
}

hand_means <- function() {
  matrix(c(2, 8, 2,
           0, 10, 5),
         nrow = 2, byrow = TRUE,
         dimnames = list(c("GeneA", "GeneB"), c("Granule", "Purkinje", "DCN")))
}

test_that("raw chain matches the hand calculation, including the merged DCN label", {
  local_run_dir()
  expect_output(raw <- run_chain(hand_expression(), hand_metadata(), real_mouse_lookup(), "raw"))
  expect_same_matrix(raw, hand_means())
})

test_that("percent chain matches the hand calculation", {
  local_run_dir()
  expect_output(pct <- run_chain(hand_expression(), hand_metadata(), real_mouse_lookup(), "percent"))
  expected <- hand_means() / rowSums(hand_means()) * 100
  expect_equal(pct["GeneA", "Purkinje"], 100 * 8 / 12)
  expect_equal(pct["GeneB", "DCN"], 100 * 5 / 15)
  expect_same_matrix(pct, expected)
})

test_that("log chain matches the hand calculation", {
  local_run_dir()
  expect_output(logged <- run_chain(hand_expression(), hand_metadata(), real_mouse_lookup(), "log"))
  expect_same_matrix(logged, log1p(hand_means()))
})

test_that("reports for the hand-checked run count the unmapped cell", {
  local_run_dir()
  write_output_reports(label_cells(hand_metadata(), "mouse", real_mouse_lookup()))
  excluded <- read_quiet("results/excluded_subclasses_report.csv")
  expect_equal(excluded$original_label, "318 Astro-NT NN")
  expect_equal(excluded$n_excluded, 1)
})
