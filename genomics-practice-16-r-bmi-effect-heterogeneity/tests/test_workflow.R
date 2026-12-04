# Integration checks run in a temporary copy of the genuine inputs.
test_workflow <- function() {
  original <- getwd()
  work <- tempfile("project16-workflow-")
  dir.create(work)
  on.exit({setwd(original); unlink(work, recursive = TRUE)}, add = TRUE)
  for (d in c("R", "data")) dir.create(file.path(work, d))
  files <- c("run_pipeline.R", "R/analysis.R", "config.R",
    "data/men_subset.tsv.gz", "data/women_subset.tsv.gz",
    "data/integrity.csv", "data/source_manifest.json", "data/source_max_n.csv")
  for (f in files) stopifnot(file.copy(f, file.path(work, f)))
  setwd(work)
  count <- 0L
  check <- function(x) {
    stopifnot(isTRUE(x))
    count <<- count + 1L
  }
  run <- function(args = character()) {
    env <- new.env(parent = globalenv())
    env$commandArgs <- function(trailingOnly = FALSE) args
    invisible(capture.output(source("run_pipeline.R", local = env)))
  }
  refused <- function(args = character(), pattern) {
    tryCatch({run(args); FALSE}, error = function(e) grepl(pattern, conditionMessage(e)))
  }
  run("--dry-run")
  check(!dir.exists("outputs"))
  run()
  check(file.exists("outputs/receipt.csv"))
  declared <- list.files("outputs", full.names = TRUE)
  before <- tools::md5sum(declared)
  run()
  check(identical(before, tools::md5sum(declared)))
  numeric_files <- setdiff(list.files("outputs", pattern = "\\.csv$", full.names = TRUE),
                           "outputs/receipt.csv")
  numeric_hashes <- tools::md5sum(numeric_files)
  cat("corrupted", file = "outputs/summary.csv", append = TRUE)
  check(refused(pattern = "stale output"))
  run("--force")
  check(identical(numeric_hashes, tools::md5sum(numeric_files)))
  config <- readLines("config.R")
  writeLines("list(alpha = -1)", "config.R")
  check(refused("--force", "Invalid configuration"))
  writeLines(config, "config.R")
  con <- file("data/men_subset.tsv.gz", "ab")
  writeBin(as.raw(1), con)
  close(con)
  check(refused("--force", "Input hash mismatch"))
  cat(count, "workflow integration checks passed.\n")
}
test_workflow()
