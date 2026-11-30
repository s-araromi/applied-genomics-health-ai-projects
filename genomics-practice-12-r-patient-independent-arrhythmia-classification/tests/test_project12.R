#!/usr/bin/env Rscript

source(file.path("R", "wfdb_io.R"))
source(file.path("R", "feature_engineering.R"))
source(file.path("R", "modeling.R"))

passed <- 0L
check <- function(description, expression) {
  force(expression)
  passed <<- passed + 1L
  cat(sprintf("ok %02d - %s\n", passed, description))
}

check("record partitions cover 44 unique records", {
  partitions <- read.csv(file.path("data", "record_partitions.csv"), stringsAsFactors = FALSE,
                         colClasses = c(record = "character"))
  stopifnot(nrow(partitions) == 44L, !anyDuplicated(partitions$record),
            sum(partitions$partition == "train") == 23L,
            sum(partitions$partition == "test") == 21L)
})

check("same-subject records 201 and 202 remain together", {
  stopifnot(all(partitions$partition[partitions$record %in% c("201", "202")] == "train"))
})

check("source manifest pins all three files for every record", {
  manifest <- read.csv(file.path("data", "source_manifest.csv"), stringsAsFactors = FALSE,
                       colClasses = c(record = "character"))
  stopifnot(nrow(manifest) == 132L, all(table(manifest$record) == 3L),
            all(grepl("^https://physionet.org/files/mitdb/1.0.0/", manifest$url)),
            all(nchar(manifest$sha256) == 64L), all(manifest$size_bytes > 0))
})

check("reference assessment records active open licensed data", {
  assessment <- read.csv(file.path("data", "reference_assessment.csv"), stringsAsFactors = FALSE)
  stopifnot(any(assessment$item == "dataset_record" & assessment$assessment == "active"),
            any(assessment$item == "license" & assessment$assessment == "ODC-By-1.0"))
})

check("format 212 genuine prefix decodes to expected ADC values", {
  digital <- decode_format_212(file.path("tests", "fixtures", "100_first_10_seconds.dat"))
  stopifnot(nrow(digital) == 3600L,
            identical(as.integer(digital[1L, ]), c(995L, 1011L)),
            identical(as.integer(digital[9L, ]), c(1000L, 1008L)))
})

check("genuine header exposes the expected sampling and lead metadata", {
  header <- read_wfdb_header(file.path("tests", "fixtures", "100.hea"))
  stopifnot(header$sampling_hz == 360, header$n_samples == 650000L,
            header$signals[[1L]]$lead == "MLII", header$signals[[1L]]$gain == 200)
})

check("genuine annotations decode to published record positions", {
  annotations <- read_wfdb_annotations(file.path("tests", "fixtures", "100.atr"))
  stopifnot(annotations$sample[[1L]] == 18L, annotations$symbol[[1L]] == "+",
            identical(annotations$sample[2L:6L], c(77, 370, 662, 946, 1231)),
            all(annotations$symbol[2L:6L] == "N"))
})

check("AAMI mapping distinguishes normal supraventricular ventricular fusion and paced classes", {
  stopifnot(identical(aami_class(c("N", "A", "V", "F", "/")),
                      c("N", "S", "V", "F", "Q")))
})

check("derived manifest matches the bundled feature table", {
  derived <- read.csv(file.path("data", "derived_manifest.csv"), stringsAsFactors = FALSE)
  info <- file.info(file.path("data", derived$file[[1L]]))
  stopifnot(info$size == derived$size_bytes[[1L]], nchar(derived$sha256[[1L]]) == 64L)
})

check("genuine feature table has verified coverage", {
  features_all <- read.csv(gzfile(file.path("data", "beat_features.csv.gz")),
                           stringsAsFactors = FALSE, colClasses = c(record = "character"))
  stopifnot(nrow(features_all) == 100645L, length(unique(features_all$record)) == 44L,
            all(features_all$lead == "MLII"), !anyNA(features_all$aami_class))
})

check("binary endpoint excludes only fusion and unclassifiable beats", {
  excluded <- is.na(features_all$target_ventricular)
  stopifnot(sum(excluded) == 817L, all(features_all$aami_class[excluded] %in% c("F", "Q")),
            all(features_all$target_ventricular[features_all$aami_class == "V"] == 1L))
})

check("training and held-out event counts reconcile", {
  eligible <- features_all[!is.na(features_all$target_ventricular), ]
  train <- eligible[eligible$partition == "train", ]
  test <- eligible[eligible$partition == "test", ]
  stopifnot(nrow(train) == 52688L, sum(train$target_ventricular) == 3807L,
            nrow(test) == 47140L, sum(test$target_ventricular) == 3200L)
})

check("preprocessing parameters are learned from training rows only", {
  toy_train <- data.frame(a = c(1, 2, 3), b = c(10, 20, 30))
  prep <- fit_preprocessor(toy_train, c("a", "b"))
  transformed <- apply_preprocessor(data.frame(a = 1000, b = -1000), prep)
  stopifnot(transformed$a[[1L]] <= max(apply_preprocessor(toy_train, prep)$a),
            transformed$b[[1L]] >= min(apply_preprocessor(toy_train, prep)$b))
})

check("record-grouped folds never split a record", {
  assignment <- assign_record_folds(train, folds = 5L)
  mapped <- unname(assignment[train$record])
  stopifnot(length(unique(mapped)) == 5L,
            all(vapply(split(mapped, train$record), function(x) length(unique(x)) == 1L, logical(1L))))
})

check("metric functions agree with an exact small example", {
  y <- c(0L, 0L, 1L, 1L)
  p <- c(0.1, 0.4, 0.35, 0.8)
  stopifnot(abs(auc_roc(y, p) - 0.75) < 1e-12,
            abs(average_precision(y, p) - (1 + 2 / 3) / 2) < 1e-12)
})

check("reported primary metrics reconcile with saved predictions", {
  predictions <- read.csv(gzfile(file.path("outputs", "test_predictions.csv.gz")),
                          stringsAsFactors = FALSE, colClasses = c(record = "character"))
  summary <- read.csv(file.path("outputs", "analysis_summary.csv"), stringsAsFactors = FALSE)
  threshold <- summary$value[summary$metric == "oof_selected_threshold"]
  metrics <- classification_metrics(predictions$target_ventricular,
                                    predictions$probability, threshold)
  stopifnot(abs(metrics[["auroc"]] - summary$value[summary$metric == "test_AUROC"]) < 1e-12,
            abs(metrics[["f1"]] - summary$value[summary$metric == "test_F1"]) < 1e-12)
})

check("bootstrap intervals contain each point estimate", {
  intervals <- read.csv(file.path("outputs", "cluster_bootstrap_intervals.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(intervals) == 7L, all(intervals$bootstrap_replicates == 1000L),
            all(intervals$lower_95 <= intervals$estimate),
            all(intervals$estimate <= intervals$upper_95))
})

check("model ablations show complementary timing and morphology information", {
  comparison <- read.csv(file.path("outputs", "model_comparison.csv"), stringsAsFactors = FALSE)
  combined <- comparison[comparison$model == "Combined", ]
  stopifnot(nrow(comparison) == 3L,
            combined$auroc > max(comparison$auroc[comparison$model != "Combined"]),
            combined$average_precision > max(comparison$average_precision[comparison$model != "Combined"]))
})

check("saved figure and report are non-empty", {
  stopifnot(file.info(file.path("outputs", "arrhythmia_classification_overview.svg"))$size > 10000,
            file.info(file.path("outputs", "arrhythmia_classification_overview.png"))$size > 10000,
            file.info(file.path("outputs", "arrhythmia_classification_report.md"))$size > 500)
})

cat(sprintf("\n%d tests passed; genuine PhysioNet subset and saved outputs verified.\n", passed))
