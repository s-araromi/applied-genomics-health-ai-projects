#!/usr/bin/env Rscript

source(file.path("R", "wfdb_io.R"))
source(file.path("R", "feature_engineering.R"))
arguments <- commandArgs(trailingOnly = TRUE)
raw_directory <- if (length(arguments) >= 1L) arguments[[1L]] else file.path("data", "raw")
output_path <- if (length(arguments) >= 2L) arguments[[2L]] else
  file.path("data", "beat_features_rebuilt.csv.gz")
partitions <- read.csv(file.path("data", "record_partitions.csv"),
                       stringsAsFactors = FALSE, colClasses = c(record = "character"))
expected <- unlist(lapply(partitions$record, function(record) paste0(record, c(".hea", ".dat", ".atr"))))
missing <- expected[!file.exists(file.path(raw_directory, expected))]
if (length(missing)) stop("Missing source files; run retrieve_source_data.py first: ", paste(missing, collapse = ", "))
features <- build_feature_table(raw_directory, partitions)
if (nrow(features) != 100645L) stop("Rebuilt feature count differs from the verified result")
connection <- gzfile(output_path, open = "wt")
on.exit(close(connection), add = TRUE)
write.csv(features, connection, row.names = FALSE)
cat("Rebuilt", nrow(features), "genuine beat-level feature rows at", output_path, "\n")
