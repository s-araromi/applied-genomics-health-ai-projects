primary_features <- function() {
  c("prematurity_ratio", "pause_ratio", "qrs_proxy_ms", "amplitude_range_mv")
}

clamp_probability <- function(value, epsilon = 1e-7) {
  pmin(pmax(value, epsilon), 1 - epsilon)
}

fit_preprocessor <- function(data, features) {
  lower <- vapply(data[features], quantile, numeric(1L), probs = 0.005,
                  names = FALSE, na.rm = TRUE, type = 8)
  upper <- vapply(data[features], quantile, numeric(1L), probs = 0.995,
                  names = FALSE, na.rm = TRUE, type = 8)
  clipped <- data[features]
  for (feature in features) clipped[[feature]] <- pmin(pmax(clipped[[feature]], lower[[feature]]), upper[[feature]])
  center <- vapply(clipped, mean, numeric(1L))
  scale <- vapply(clipped, sd, numeric(1L))
  if (any(!is.finite(scale)) || any(scale <= 0)) stop("Non-variable model feature")
  list(features = features, lower = lower, upper = upper,
       center = center, scale = scale)
}

apply_preprocessor <- function(data, preprocessor) {
  output <- data[preprocessor$features]
  for (feature in preprocessor$features) {
    value <- pmin(pmax(output[[feature]], preprocessor$lower[[feature]]),
                  preprocessor$upper[[feature]])
    output[[feature]] <- (value - preprocessor$center[[feature]]) /
      preprocessor$scale[[feature]]
  }
  output
}

fit_logistic_model <- function(data, features) {
  preprocessor <- fit_preprocessor(data, features)
  design <- apply_preprocessor(data, preprocessor)
  design$target <- data$target_ventricular
  fit <- suppressWarnings(glm(target ~ ., data = design, family = binomial(),
                              control = glm.control(maxit = 50L)))
  if (!isTRUE(fit$converged) || any(!is.finite(coef(fit)))) {
    stop("Logistic model did not converge")
  }
  list(fit = fit, preprocessor = preprocessor)
}

predict_logistic_model <- function(model, new_data) {
  design <- apply_preprocessor(new_data, model$preprocessor)
  as.numeric(predict(model$fit, newdata = design, type = "response"))
}

assign_record_folds <- function(data, folds = 5L) {
  by_record <- aggregate(target_ventricular ~ record, data = data,
                         FUN = function(value) c(events = sum(value), n = length(value)))
  counts <- data.frame(record = by_record$record,
                       events = by_record$target_ventricular[, "events"],
                       n = by_record$target_ventricular[, "n"])
  counts <- counts[order(-counts$events, -counts$n, counts$record), ]
  event_total <- rep(0, folds)
  row_total <- rep(0, folds)
  assignment <- integer(nrow(counts))
  for (index in seq_len(nrow(counts))) {
    candidate <- which(event_total == min(event_total))
    if (length(candidate) > 1L) candidate <- candidate[which.min(row_total[candidate])]
    selected <- candidate[[1L]]
    assignment[[index]] <- selected
    event_total[[selected]] <- event_total[[selected]] + counts$events[[index]]
    row_total[[selected]] <- row_total[[selected]] + counts$n[[index]]
  }
  setNames(assignment, counts$record)
}

cross_validated_predictions <- function(data, features, folds = 5L) {
  assignment <- assign_record_folds(data, folds)
  output <- rep(NA_real_, nrow(data))
  fold_id <- unname(assignment[as.character(data$record)])
  for (fold in seq_len(folds)) {
    validation <- fold_id == fold
    model <- fit_logistic_model(data[!validation, , drop = FALSE], features)
    output[validation] <- predict_logistic_model(model, data[validation, , drop = FALSE])
  }
  if (any(!is.finite(output))) stop("Incomplete cross-validated predictions")
  list(probability = output, fold = fold_id, record_folds = assignment)
}

fit_platt_calibrator <- function(probability, outcome) {
  logit <- qlogis(clamp_probability(probability))
  fit <- suppressWarnings(glm(outcome ~ logit, family = binomial(),
                              control = glm.control(maxit = 50L)))
  if (!isTRUE(fit$converged) || any(!is.finite(coef(fit)))) stop("Calibration model failed")
  fit
}

apply_platt_calibrator <- function(calibrator, probability) {
  as.numeric(plogis(coef(calibrator)[[1L]] + coef(calibrator)[[2L]] *
                       qlogis(clamp_probability(probability))))
}

choose_f1_threshold <- function(probability, outcome) {
  order_index <- order(probability, decreasing = TRUE)
  sorted_y <- outcome[order_index]
  true_positive <- cumsum(sorted_y == 1L)
  false_positive <- cumsum(sorted_y == 0L)
  false_negative <- sum(sorted_y == 1L) - true_positive
  f1 <- 2 * true_positive / pmax(1, 2 * true_positive + false_positive + false_negative)
  best <- which.max(f1)
  list(threshold = probability[order_index][[best]], f1 = f1[[best]])
}

auc_roc <- function(outcome, probability) {
  positive <- sum(outcome == 1L)
  negative <- sum(outcome == 0L)
  if (positive == 0L || negative == 0L) return(NA_real_)
  ranks <- rank(probability, ties.method = "average")
  (sum(ranks[outcome == 1L]) - positive * (positive + 1) / 2) /
    (positive * negative)
}

average_precision <- function(outcome, probability) {
  positive <- sum(outcome == 1L)
  if (positive == 0L) return(NA_real_)
  order_index <- order(probability, decreasing = TRUE)
  sorted_y <- outcome[order_index]
  precision <- cumsum(sorted_y == 1L) / seq_along(sorted_y)
  sum(precision[sorted_y == 1L]) / positive
}

classification_metrics <- function(outcome, probability, threshold) {
  prediction <- as.integer(probability >= threshold)
  tp <- sum(prediction == 1L & outcome == 1L)
  fp <- sum(prediction == 1L & outcome == 0L)
  tn <- sum(prediction == 0L & outcome == 0L)
  fn <- sum(prediction == 0L & outcome == 1L)
  precision <- if ((tp + fp) == 0L) NA_real_ else tp / (tp + fp)
  sensitivity <- if ((tp + fn) == 0L) NA_real_ else tp / (tp + fn)
  specificity <- if ((tn + fp) == 0L) NA_real_ else tn / (tn + fp)
  f1 <- if (!is.finite(precision) || !is.finite(sensitivity) ||
            precision + sensitivity == 0) NA_real_ else
    2 * precision * sensitivity / (precision + sensitivity)
  c(n = length(outcome), events = sum(outcome), prevalence = mean(outcome),
    auroc = auc_roc(outcome, probability),
    average_precision = average_precision(outcome, probability),
    brier = mean((probability - outcome) ^ 2), threshold = threshold,
    sensitivity = sensitivity, specificity = specificity,
    precision = precision, f1 = f1, tp = tp, fp = fp, tn = tn, fn = fn)
}

calibration_statistics <- function(outcome, probability) {
  logit <- qlogis(clamp_probability(probability))
  slope_fit <- suppressWarnings(glm(outcome ~ logit, family = binomial()))
  intercept_fit <- suppressWarnings(glm(outcome ~ offset(logit), family = binomial()))
  c(intercept = coef(intercept_fit)[[1L]], slope = coef(slope_fit)[[2L]])
}

cluster_bootstrap_metrics <- function(data, probability, threshold,
                                      replicates = 1000L, seed = 12012L) {
  records <- sort(unique(as.character(data$record)))
  index_by_record <- split(seq_len(nrow(data)), as.character(data$record))
  metric_names <- c("auroc", "average_precision", "brier", "sensitivity",
                    "specificity", "precision", "f1")
  draws <- matrix(NA_real_, nrow = replicates, ncol = length(metric_names),
                  dimnames = list(NULL, metric_names))
  set.seed(seed)
  for (iteration in seq_len(replicates)) {
    sampled <- sample(records, length(records), replace = TRUE)
    indices <- unlist(index_by_record[sampled], use.names = FALSE)
    metrics <- classification_metrics(data$target_ventricular[indices],
                                      probability[indices], threshold)
    draws[iteration, ] <- metrics[metric_names]
  }
  data.frame(
    metric = metric_names,
    estimate = classification_metrics(data$target_ventricular, probability,
                                      threshold)[metric_names],
    lower_95 = apply(draws, 2L, quantile, probs = 0.025, na.rm = TRUE, type = 8),
    upper_95 = apply(draws, 2L, quantile, probs = 0.975, na.rm = TRUE, type = 8),
    bootstrap_replicates = replicates,
    stringsAsFactors = FALSE)
}

roc_points <- function(outcome, probability) {
  order_index <- order(probability, decreasing = TRUE)
  y <- outcome[order_index]
  data.frame(false_positive_rate = c(0, cumsum(y == 0L) / sum(y == 0L)),
             true_positive_rate = c(0, cumsum(y == 1L) / sum(y == 1L)))
}

precision_recall_points <- function(outcome, probability) {
  order_index <- order(probability, decreasing = TRUE)
  y <- outcome[order_index]
  tp <- cumsum(y == 1L)
  data.frame(recall = tp / sum(y == 1L), precision = tp / seq_along(y))
}

calibration_bins <- function(outcome, probability, bins = 10L) {
  breaks <- unique(quantile(probability, probs = seq(0, 1, length.out = bins + 1L),
                            names = FALSE, type = 8))
  group <- cut(probability, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  output <- aggregate(cbind(predicted = probability, observed = outcome),
                      by = list(bin = group), FUN = mean)
  output$n <- as.integer(table(group)[as.character(output$bin)])
  output
}
