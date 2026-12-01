#!/usr/bin/env Rscript
# Runs every test in test/testthat/. Works from any working directory:
#   Rscript test/run_tests.R

args <- commandArgs(trailingOnly = FALSE)
script_path <- normalizePath(sub("^--file=", "", args[grep("^--file=", args)]))
testthat::test_dir(file.path(dirname(script_path), "testthat"), stop_on_failure = TRUE)
