# Integration tests: run the heatmap function chain end to end
#   filter_low_expression -> label_cells -> mean_counts_by_cell_type -> transform_heatmap_matrix
# using the real mouse lookup table from lookup_tables/.

real_mouse_lookup <- function() {
  read_quiet(file.path(repo_root, "lookup_tables", "cerebellum_subclass_lookup_mouse.csv"))
}

run_chain <- function(expression, metadata, lookup, transform, min_expression = 10) {
  expression <- filter_low_expression(expression, min_expression)
  cell_labels <- label_cells(metadata, "mouse", lookup)
  mean_counts <- mean_counts_by_cell_type(expression, cell_labels)
  transform_heatmap_matrix(mean_counts, transform)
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

# ---- Normalized chain on the same hand-checked data ----
# Stand-in normalized values are log2(count + 1). The filter still runs on raw counts, so GeneLow is dropped.
# Cell-type values are the mean of the logged values:
#   GeneA  Granule (log2 2 + log2 4)/2 = 1.5, Purkinje log2 9,  DCN (log2 5 + log2 1)/2
#   GeneB  Granule 0,                         Purkinje log2 11, DCN (log2 1 + log2 11)/2

test_that("normalized chain filters on raw counts and averages the normalized values", {
  local_run_dir()
  expect_output(filtered <- filter_low_expression(hand_expression(), 10))
  normalized <- hand_expression() %>%
    mutate(across(-cell_label, ~ log2(.x + 1))) %>%
    select(all_of(colnames(filtered)))
  cell_labels <- label_cells(hand_metadata(), "mouse", real_mouse_lookup())
  result <- transform_heatmap_matrix(mean_counts_by_cell_type(normalized, cell_labels), "normalized")

  expected <- matrix(c(1.5, log2(9), log2(5) / 2,
                       0, log2(11), log2(11) / 2),
                     nrow = 2, byrow = TRUE,
                     dimnames = list(c("GeneA", "GeneB"), c("Granule", "Purkinje", "DCN")))
  expect_same_matrix(result, expected)
})

test_that("reports for the hand-checked run count the unmapped cell", {
  local_run_dir()
  write_output_reports(label_cells(hand_metadata(), "mouse", real_mouse_lookup()))
  excluded <- read_quiet("results/excluded_subclasses_report.csv")
  expect_equal(excluded$original_label, c("318 Astro-NT NN", "Total"))
  expect_equal(excluded$n_excluded, c(1, 1))
})

# ---- Violin chain on the same hand-checked data ----
#   filter_low_expression -> label_cells -> mean_counts_by_cell -> transform_violin_matrix
# After the filter only GeneA and GeneB remain, so each cell's mean is (GeneA + GeneB) / 2:
#   g1 0.5, g2 1.5 (Granule);  p1 9 (Purkinje);  d1 2, d2 5 (both merged into DCN);  x1 dropped

test_that("violin chain matches the hand calculation, including the merged DCN label", {
  local_run_dir()
  expect_output(expression <- filter_low_expression(hand_expression(), 10))
  cell_labels <- label_cells(hand_metadata(), "mouse", real_mouse_lookup())
  violin_df <- mean_counts_by_cell(expression, cell_labels) %>% arrange(cell_label)

  expect_equal(violin_df$cell_label, c("d1", "d2", "g1", "g2", "p1"))
  expect_equal(violin_df$new_label, c("DCN", "DCN", "Granule", "Granule", "Purkinje"))
  expect_equal(violin_df$mean_expression, c(2, 5, 0.5, 1.5, 9))
  expect_equal(transform_violin_matrix(violin_df, "log")$mean_expression, log1p(c(2, 5, 0.5, 1.5, 9)))
})
