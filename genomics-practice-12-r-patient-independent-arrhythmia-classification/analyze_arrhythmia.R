#!/usr/bin/env Rscript

locate <- function(primary, fallback) if (file.exists(primary)) primary else fallback
source(locate(file.path("R", "modeling.R"), "modeling.R"))

data_path <- locate(file.path("data", "beat_features.csv.gz"), "beat_features.csv.gz")
output_directory <- "outputs"
dir.create(output_directory, showWarnings = FALSE, recursive = TRUE)

features_all <- read.csv(gzfile(data_path), stringsAsFactors = FALSE,
                         colClasses = c(record = "character"))
if (nrow(features_all) != 100645L) stop("Unexpected genuine feature-table row count")
eligible <- features_all[!is.na(features_all$target_ventricular), , drop = FALSE]
eligible$target_ventricular <- as.integer(eligible$target_ventricular)
train <- eligible[eligible$partition == "train", , drop = FALSE]
test <- eligible[eligible$partition == "test", , drop = FALSE]
if (length(unique(train$record)) != 23L || length(unique(test$record)) != 21L) {
  stop("Unexpected record partition")
}
if ("201" %in% test$record || "202" %in% test$record) {
  stop("Records 201 and 202 must remain together in training")
}

features <- primary_features()
cross_validation <- cross_validated_predictions(train, features, folds = 5L)
threshold_selection <- choose_f1_threshold(cross_validation$probability,
                                           train$target_ventricular)
calibrator <- fit_platt_calibrator(cross_validation$probability,
                                   train$target_ventricular)
final_model <- fit_logistic_model(train, features)
test_probability <- predict_logistic_model(final_model, test)
test_probability_platt <- apply_platt_calibrator(calibrator, test_probability)
primary_metrics <- classification_metrics(test$target_ventricular,
                                          test_probability,
                                          threshold_selection$threshold)
primary_calibration <- calibration_statistics(test$target_ventricular,
                                              test_probability)
platt_calibration <- calibration_statistics(test$target_ventricular,
                                            test_probability_platt)

model_definitions <- list(
  `RR timing` = c("prematurity_ratio", "pause_ratio"),
  Morphology = c("qrs_proxy_ms", "amplitude_range_mv"),
  Combined = features)
model_probabilities <- list()
comparison_rows <- lapply(names(model_definitions), function(name) {
  model <- fit_logistic_model(train, model_definitions[[name]])
  probability <- predict_logistic_model(model, test)
  model_probabilities[[name]] <<- probability
  data.frame(model = name,
             features = paste(model_definitions[[name]], collapse = "; "),
             n_test_beats = nrow(test), events = sum(test$target_ventricular),
             auroc = auc_roc(test$target_ventricular, probability),
             average_precision = average_precision(test$target_ventricular, probability),
             brier = mean((probability - test$target_ventricular) ^ 2),
             stringsAsFactors = FALSE)
})
model_comparison <- do.call(rbind, comparison_rows)

calibration_comparison <- data.frame(
  probability = c("Primary uncalibrated", "OOF Platt sensitivity"),
  brier = c(mean((test_probability - test$target_ventricular) ^ 2),
            mean((test_probability_platt - test$target_ventricular) ^ 2)),
  calibration_intercept = c(primary_calibration[["intercept"]],
                            platt_calibration[["intercept"]]),
  calibration_slope = c(primary_calibration[["slope"]],
                        platt_calibration[["slope"]]),
  stringsAsFactors = FALSE)

bootstrap <- cluster_bootstrap_metrics(test, test_probability,
                                       threshold_selection$threshold,
                                       replicates = 1000L, seed = 12012L)

record_rows <- lapply(sort(unique(test$record)), function(record_id) {
  selected <- test$record == record_id
  values <- classification_metrics(test$target_ventricular[selected],
                                   test_probability[selected],
                                   threshold_selection$threshold)
  data.frame(record = record_id, t(values), row.names = NULL,
             check.names = FALSE)
})
record_performance <- do.call(rbind, record_rows)

coefficient_names <- names(coef(final_model$fit))
feature_descriptions <- c(
  `(Intercept)` = "Model intercept",
  prematurity_ratio = "Previous RR interval divided by local RR median",
  pause_ratio = "Next RR interval divided by local RR median",
  qrs_proxy_ms = "Threshold-based QRS morphology width proxy",
  amplitude_range_mv = "Peak-to-peak amplitude in the QRS window")
coefficient_summary <- data.frame(
  term = coefficient_names,
  description = unname(feature_descriptions[coefficient_names]),
  standardized_coefficient = unname(coef(final_model$fit)),
  odds_ratio_per_sd = exp(unname(coef(final_model$fit))),
  stringsAsFactors = FALSE)

oof_predictions <- train[c("record", "sample", "symbol", "aami_class",
                            "target_ventricular")]
oof_predictions$fold <- cross_validation$fold
oof_predictions$probability <- cross_validation$probability
test_predictions <- test[c("record", "sample", "symbol", "aami_class",
                            "target_ventricular")]
test_predictions$probability <- test_probability
test_predictions$platt_probability_sensitivity <- test_probability_platt
test_predictions$predicted_class <- as.integer(test_probability >=
                                                threshold_selection$threshold)

class_counts <- as.data.frame(table(features_all$partition, features_all$aami_class),
                              stringsAsFactors = FALSE)
names(class_counts) <- c("partition", "aami_class", "beats")
class_counts <- class_counts[class_counts$beats > 0, ]
source_qc <- data.frame(
  metric = c("records_total", "records_train", "records_test",
             "feature_rows", "eligible_binary_rows", "excluded_F_or_Q_rows",
             "train_ventricular_beats", "test_ventricular_beats"),
  value = c(length(unique(features_all$record)), length(unique(train$record)),
            length(unique(test$record)), nrow(features_all), nrow(eligible),
            sum(is.na(features_all$target_ventricular)),
            sum(train$target_ventricular), sum(test$target_ventricular)),
  stringsAsFactors = FALSE)

summary_table <- data.frame(
  metric = c("train_records", "test_records", "train_eligible_beats",
             "test_eligible_beats", "test_ventricular_beats",
             "oof_selected_threshold", "test_AUROC", "test_average_precision",
             "test_Brier", "test_sensitivity", "test_specificity",
             "test_precision", "test_F1", "test_calibration_intercept",
             "test_calibration_slope"),
  value = c(length(unique(train$record)), length(unique(test$record)),
            nrow(train), nrow(test), sum(test$target_ventricular),
            threshold_selection$threshold, primary_metrics[["auroc"]],
            primary_metrics[["average_precision"]], primary_metrics[["brier"]],
            primary_metrics[["sensitivity"]], primary_metrics[["specificity"]],
            primary_metrics[["precision"]], primary_metrics[["f1"]],
            primary_calibration[["intercept"]], primary_calibration[["slope"]]),
  stringsAsFactors = FALSE)

write.csv(summary_table, file.path(output_directory, "analysis_summary.csv"), row.names = FALSE)
write.csv(model_comparison, file.path(output_directory, "model_comparison.csv"), row.names = FALSE)
write.csv(calibration_comparison, file.path(output_directory, "calibration_comparison.csv"), row.names = FALSE)
write.csv(bootstrap, file.path(output_directory, "cluster_bootstrap_intervals.csv"), row.names = FALSE)
write.csv(record_performance, file.path(output_directory, "record_performance.csv"), row.names = FALSE)
write.csv(coefficient_summary, file.path(output_directory, "coefficient_summary.csv"), row.names = FALSE)
write.csv(class_counts, file.path(output_directory, "class_counts.csv"), row.names = FALSE)
write.csv(source_qc, file.path(output_directory, "source_qc.csv"), row.names = FALSE)
write.csv(data.frame(record = names(cross_validation$record_folds),
                     fold = unname(cross_validation$record_folds)),
          file.path(output_directory, "training_record_folds.csv"), row.names = FALSE)
write.csv(oof_predictions, gzfile(file.path(output_directory, "oof_predictions.csv.gz")), row.names = FALSE)
write.csv(test_predictions, gzfile(file.path(output_directory, "test_predictions.csv.gz")), row.names = FALSE)

roc_data <- lapply(model_probabilities, function(value) roc_points(test$target_ventricular, value))
pr_data <- lapply(model_probabilities, function(value) precision_recall_points(test$target_ventricular, value))
calibration_data <- calibration_bins(test$target_ventricular, test_probability, bins = 10L)
write.csv(roc_data[["Combined"]], file.path(output_directory, "combined_roc_curve.csv"), row.names = FALSE)
write.csv(pr_data[["Combined"]], file.path(output_directory, "combined_precision_recall_curve.csv"), row.names = FALSE)
write.csv(calibration_data, file.path(output_directory, "combined_calibration_curve.csv"), row.names = FALSE)

plot_file <- file.path(output_directory, "arrhythmia_classification_overview.svg")
svg(plot_file, width = 11, height = 8.5, pointsize = 10)
par(mfrow = c(2, 2), mar = c(4.1, 4.3, 2.5, 1.2), las = 1)
colors <- c("#737373", "#D97706", "#0F766E")
plot(0:1, 0:1, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "False-positive rate", ylab = "True-positive rate",
     main = "Held-out record ROC", asp = 1)
abline(0, 1, lty = 3, col = "#BDBDBD")
for (index in seq_along(roc_data)) lines(roc_data[[index]], col = colors[[index]], lwd = 2)
legend("bottomright", legend = sprintf("%s (%.3f)", model_comparison$model,
                                       model_comparison$auroc), col = colors, lwd = 2, bty = "n")
plot(0:1, 0:1, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Recall", ylab = "Precision",
     main = "Held-out record precision–recall")
abline(h = mean(test$target_ventricular), lty = 3, col = "#BDBDBD")
for (index in seq_along(pr_data)) lines(pr_data[[index]], col = colors[[index]], lwd = 2)
legend("topright", legend = sprintf("%s (%.3f)", model_comparison$model,
                                    model_comparison$average_precision),
       col = colors, lwd = 2, bty = "n")
plot(calibration_data$predicted, calibration_data$observed, pch = 19, col = "#0F766E",
     xlim = c(0, 1), ylim = c(0, 1), xlab = "Mean predicted probability",
     ylab = "Observed ventricular fraction", main = "Calibration by probability decile")
abline(0, 1, lty = 3, col = "#737373")
coefs <- coefficient_summary[coefficient_summary$term != "(Intercept)", ]
ordered <- order(coefs$standardized_coefficient)
barplot(coefs$standardized_coefficient[ordered], horiz = TRUE,
        names.arg = gsub("_", " ", coefs$term[ordered]), las = 1,
        col = ifelse(coefs$standardized_coefficient[ordered] > 0, "#0F766E", "#B91C1C"),
        xlab = "Standardized log-odds coefficient", main = "Transparent model coefficients")
abline(v = 0, col = "#404040")
dev.off()

report <- c(
  "# Patient-independent arrhythmia classification report",
  "",
  sprintf("The primary held-out evaluation contained %s eligible beats from %s records; %s beats were ventricular.",
          format(nrow(test), big.mark = ","), length(unique(test$record)),
          format(sum(test$target_ventricular), big.mark = ",")),
  "Records 201 and 202, which come from the same person, were both retained in training and never split across evaluation partitions.",
  "",
  sprintf("The combined four-feature logistic model achieved AUROC %.3f and average precision %.3f.",
          primary_metrics[["auroc"]], primary_metrics[["average_precision"]]),
  sprintf("At the threshold %.3f selected only from out-of-fold training predictions, sensitivity was %.3f, specificity %.3f, precision %.3f, and F1 %.3f.",
          threshold_selection$threshold, primary_metrics[["sensitivity"]],
          primary_metrics[["specificity"]], primary_metrics[["precision"]],
          primary_metrics[["f1"]]),
  sprintf("The uncalibrated test Brier score was %.4f; the OOF Platt sensitivity analysis produced %.4f and was not promoted to the primary model.",
          calibration_comparison$brier[[1L]], calibration_comparison$brier[[2L]]),
  "",
  "These results show discrimination within this historical curated database, not clinical deployment validity. The database intentionally over-represents clinically important arrhythmias, the waveform acquisition is historical, and the beat labels do not establish prospective patient benefit."
)
writeLines(report, file.path(output_directory, "arrhythmia_classification_report.md"), useBytes = TRUE)

metadata <- sprintf(paste0(
  "{\n  \"project\": \"12\",\n  \"dataset\": \"MIT-BIH Arrhythmia Database 1.0.0\",\n",
  "  \"records\": 44,\n  \"train_records\": 23,\n  \"test_records\": 21,\n",
  "  \"feature_rows\": 100645,\n  \"eligible_rows\": 99828,\n",
  "  \"bootstrap_replicates\": 1000,\n  \"seed\": 12012\n}\n"))
cat(metadata, file = file.path(output_directory, "run_metadata.json"), sep = "")

cat(sprintf("Analyzed %s genuine beats from 44 MIT-BIH records.\n",
            format(nrow(features_all), big.mark = ",")))
cat(sprintf("Held-out AUROC %.3f; average precision %.3f; F1 %.3f.\n",
            primary_metrics[["auroc"]], primary_metrics[["average_precision"]],
            primary_metrics[["f1"]]))
