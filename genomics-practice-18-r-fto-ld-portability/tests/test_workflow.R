# Integrity behavior is checked in a temporary copy of the genuine inputs.
test_workflow <- function() {
  original <- getwd()
  work <- tempfile("project18-test-")
  dir.create(work)
  on.exit({setwd(original);unlink(work,recursive=TRUE)},add=TRUE)
  for (d in c("R","data")) dir.create(file.path(work,d))
  inputs <- c("run_pipeline.R","R/analysis.R","config.R","data/fto.vcf.gz",
              "data/samples.panel","data/provenance.json","data/integrity.csv")
  for(f in inputs)stopifnot(file.copy(f,file.path(work,f)))
  setwd(work)
  checks <- 0L
  check <- function(v) {stopifnot(isTRUE(v));checks <<- checks+1L}
  run <- function(args=character()) {
    env <- new.env(parent=globalenv())
    env$commandArgs <- function(trailingOnly=FALSE)args
    invisible(capture.output(source("run_pipeline.R",local=env)))
  }
  rejected <- function(pattern) tryCatch({run();FALSE},error=function(e)grepl(pattern,conditionMessage(e)))
  run("--dry-run");check(!dir.exists("outputs"))
  run();check(file.exists("outputs/receipt.csv"))
  files <- list.files("outputs",full.names=TRUE)
  before <- tools::md5sum(files)
  run();check(identical(before,tools::md5sum(files)))
  numeric <- setdiff(list.files("outputs",pattern="\\.csv$",full.names=TRUE),"outputs/receipt.csv")
  hashes <- tools::md5sum(numeric)
  cat("tampered",file="outputs/tag_summary.csv",append=TRUE)
  check(rejected("Stale or unverified"))
  run("--force");check(identical(hashes,tools::md5sum(numeric)))
  cfg <- readLines("config.R")
  writeLines('list(anchor="rs9939609",bootstrap=1L,seed=1L,tag_threshold=.8)',"config.R")
  check(rejected("Invalid configuration"))
  writeLines(cfg,"config.R")
  con <- file("data/fto.vcf.gz","ab");writeBin(as.raw(1),con);close(con)
  check(rejected("Source input integrity"))
  cat(checks,"workflow integration checks passed.\n")
}
test_workflow()
