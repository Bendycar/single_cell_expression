# Loaded automatically by testthat before any test file runs

suppressPackageStartupMessages(library(tidyverse))

repo_root <- normalizePath(testthat::test_path("..", ".."))
source(file.path(repo_root, "scripts", "R", "common.R"))

# Several common.R functions write into ./results and ./figures, so each test that calls them
# runs inside a fresh temporary directory that is deleted when the test finishes
local_run_dir <- function(env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  withr::local_dir(dir, .local_envir = env)
  dir.create("results")
  dir.create("figures")
  invisible(dir)
}

# Toy mouse dataset with numbers small enough to check by hand.
# Subclass names are real Allen names so the toy lookup mirrors the real one.
#
#   cell  subclass               new_label  GeneA GeneB GeneEdge GeneLow
#   c1    314 CB Granule Glut    Granule      2     0      0        1
#   c2    314 CB Granule Glut    Granule      4     0      0        1
#   c3    313 CBX Purkinje Gaba  Purkinje    12    30      0        1
#   c4    327 Oligo NN           ODC          0     0      5        1
#   c5    327 Oligo NN           ODC          2     0      5        1
#   c6    318 Astro-NT NN        (unmapped)   0     6      0        4
#   total                                    20    36     10        9
toy_expression <- function() {
  tibble(
    cell_label = c("c1", "c2", "c3", "c4", "c5", "c6"),
    GeneA      = c(2, 4, 12, 0, 2, 0),
    GeneB      = c(0, 0, 30, 0, 0, 6),
    GeneEdge   = c(0, 0, 0, 5, 5, 0),
    GeneLow    = c(1, 1, 1, 1, 1, 4)
  )
}

toy_metadata <- function() {
  tibble(
    cell_label = c("c1", "c2", "c3", "c4", "c5", "c6"),
    subclass   = c("314 CB Granule Glut", "314 CB Granule Glut", "313 CBX Purkinje Gaba",
                   "327 Oligo NN", "327 Oligo NN", "318 Astro-NT NN")
  )
}

toy_lookup <- function() {
  tibble(
    allen_subclass = c("314 CB Granule Glut", "313 CBX Purkinje Gaba", "327 Oligo NN"),
    new_label      = c("Granule", "Purkinje", "ODC")
  )
}

toy_cell_labels <- function() {
  tibble(
    cell_label     = c("c1", "c2", "c3", "c4", "c5", "c6"),
    original_label = toy_metadata()$subclass,
    new_label      = c("Granule", "Granule", "Purkinje", "ODC", "ODC", NA)
  )
}

# Means of the toy data after the expression filter (GeneLow removed), worked out by hand:
#   GeneA:    Granule (2+4)/2 = 3, Purkinje 12, ODC (0+2)/2 = 1
#   GeneB:    Granule 0,           Purkinje 30, ODC 0           (c6 is unmapped, so its 6 is ignored)
#   GeneEdge: Granule 0,           Purkinje 0,  ODC (5+5)/2 = 5
toy_means <- function() {
  matrix(
    c(3, 12, 1,
      0, 30, 0,
      0,  0, 5),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("GeneA", "GeneB", "GeneEdge"), c("Granule", "Purkinje", "ODC"))
  )
}

# Per-cell means of the toy data across all four genes (the violin data), worked out by hand.
# c6 is unmapped, so it is dropped:
#   c1 (2+0+0+1)/4 = 0.75    c2 (4+0+0+1)/4 = 1.25    c3 (12+30+0+1)/4 = 10.75
#   c4 (0+0+5+1)/4 = 1.5     c5 (2+0+5+1)/4 = 2
toy_cell_means <- function() {
  data.frame(
    cell_label      = c("c1", "c2", "c3", "c4", "c5"),
    mean_expression = c(0.75, 1.25, 10.75, 1.5, 2),
    new_label       = c("Granule", "Granule", "Purkinje", "ODC", "ODC")
  )
}

read_quiet <- function(path) read_csv(path, show_col_types = FALSE)

# Turns a written heatmap CSV (gene column + one column per cell type) back into a matrix
csv_to_matrix <- function(path) {
  read_quiet(path) %>% column_to_rownames("gene") %>% as.matrix()
}

# Compares two gene x cell type matrices regardless of row and column order
expect_same_matrix <- function(actual, expected, tolerance = 1e-10) {
  expect_setequal(rownames(actual), rownames(expected))
  expect_setequal(colnames(actual), colnames(expected))
  expect_equal(actual[rownames(expected), colnames(expected)], expected, tolerance = tolerance)
}
