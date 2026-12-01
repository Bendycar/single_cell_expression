test_that("mouse cells are labelled from subclass, and unmapped subclasses get NA", {
  labels <- label_cells(toy_metadata(), "mouse", toy_lookup())

  expect_equal(colnames(labels), c("cell_label", "original_label", "new_label"))
  expect_equal(labels$cell_label, toy_metadata()$cell_label) # one row per cell, same order
  expect_equal(labels$original_label, toy_metadata()$subclass)
  expect_equal(labels$new_label, c("Granule", "Granule", "Purkinje", "ODC", "ODC", NA))
})

test_that("two subclasses can map to the same label", {
  metadata <- tibble(cell_label = c("d1", "d2"),
                     subclass = c("295 CBN Dmbx1 Gaba", "250 CBN Neurod2 Pvalb Glut"))
  lookup <- tibble(allen_subclass = c("295 CBN Dmbx1 Gaba", "250 CBN Neurod2 Pvalb Glut"),
                   new_label = c("DCN", "DCN"))
  labels <- label_cells(metadata, "mouse", lookup)
  expect_equal(labels$new_label, c("DCN", "DCN"))
})

test_that("human cells go cluster_alias -> cluster name -> label, using only the 'cluster' term set", {
  metadata <- tibble(cell_label = c("h1", "h2", "h3"), cluster_alias = c(1, 2, 3))
  membership <- tibble(
    cluster_alias = c(1, 2, 3, 1, 2),
    cluster_annotation_term_name = c("Astro_52", "Purkinje_1", "Other_9", "Astrocyte", "Purkinje"),
    cluster_annotation_term_set_name = c("cluster", "cluster", "cluster", "supercluster", "supercluster")
  )
  lookup <- tibble(cluster_name = c("Astro_52", "Purkinje_1"), new_label = c("Astrocyte", "Purkinje"))

  labels <- label_cells(metadata, "human", lookup, membership)

  expect_equal(nrow(labels), 3) # supercluster rows must not duplicate cells
  expect_equal(labels$original_label, c("Astro_52", "Purkinje_1", "Other_9"))
  expect_equal(labels$new_label, c("Astrocyte", "Purkinje", NA))
})
