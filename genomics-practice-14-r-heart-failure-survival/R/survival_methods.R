# Transparent survival modelling and inverse-probability-of-censoring metrics.
library(survival)

load_records <- function(path) {
  if (unname(tools::md5sum(path)) != '690e98e799498994da318807f5c5f476') stop('Original CSV identity mismatch')
  d <- read.csv(path, check.names = FALSE)
  required <- c('age', 'anaemia', 'creatinine_phosphokinase', 'diabetes',
                'ejection_fraction', 'high_blood_pressure', 'platelets',
                'serum_creatinine', 'serum_sodium', 'sex', 'smoking', 'time', 'DEATH_EVENT')
  if (!identical(names(d), required) || anyNA(d)) stop('Unexpected source schema or missing values')
  if (any(!is.finite(as.matrix(d))) || any(d$time <= 0) ||
      any(!d$DEATH_EVENT %in% 0:1) || any(d$serum_creatinine <= 0)) stop('Invalid records')
  if (any(!d$sex %in% 0:1) || any(d$ejection_fraction <= 0 | d$ejection_fraction > 100)) stop('Invalid clinical range')
  d$record_id <- seq_len(nrow(d)) # Source row index; not a supplied clinical identifier.
  d$age10 <- (d$age - 60) / 10
  d$ef5 <- (d$ejection_fraction - 35) / 5
  d$log2_creatinine <- log2(d$serum_creatinine)
  d$sodium5 <- (d$serum_sodium - 135) / 5
  d
}

model_formula <- function(model) {
  switch(model,
         clinical = Surv(time, DEATH_EVENT) ~ age10 + sex + ef5 + log2_creatinine + sodium5,
         demographic = Surv(time, DEATH_EVENT) ~ age10 + sex,
         stop('Unknown model'))
}

fit_cox <- function(d, model = 'clinical') {
  fit <- coxph(model_formula(model), data = d, ties = 'efron', x = TRUE, y = TRUE,
               model = TRUE, singular.ok = FALSE)
  if (any(!is.finite(coef(fit)))) stop('Non-finite coefficient')
  fit
}

step_at <- function(times, values, query, left = FALSE, initial = 1) {
  vapply(query, function(t) {
    eligible <- if (left) which(times < t) else which(times <= t)
    if (length(eligible)) values[[tail(eligible, 1L)]] else initial
  }, numeric(1))
}

predict_risk <- function(fit, newdata, horizon) {
  baseline <- basehaz(fit, centered = FALSE)
  h0 <- step_at(baseline$time, baseline$hazard, horizon, initial = 0)
  lp <- as.numeric(predict(fit, newdata = newdata, type = 'lp', reference = 'zero'))
  -expm1(-h0 * exp(lp))
}

ipcw_weights <- function(training, testing, horizon) {
  # A subject censored before/at the horizon has unknown status and zero weight.
  # Events use G(T-), whereas subjects followed beyond the horizon use G(h).
  censor <- survfit(Surv(time, 1 - DEATH_EVENT) ~ 1, data = training)
  g_event <- step_at(censor$time, censor$surv, testing$time, left = TRUE)
  g_h <- step_at(censor$time, censor$surv, horizon)
  if (g_h < .05) stop('Censoring survival too small for reliable horizon scoring')
  event <- testing$DEATH_EVENT == 1 & testing$time <= horizon
  control <- testing$time > horizon
  weight <- numeric(nrow(testing))
  if (any(g_event[event] <= 0)) stop('Nonpositive censoring probability')
  weight[event] <- 1 / g_event[event]
  weight[control] <- 1 / g_h
  list(weight = weight, event = as.integer(event), g_horizon = g_h)
}

weighted_auc <- function(event, risk, weight) {
  cases <- which(event == 1 & weight > 0)
  controls <- which(event == 0 & weight > 0)
  if (!length(cases) || !length(controls)) return(NA_real_)
  comparison <- outer(risk[cases], risk[controls], '>') +
    .5 * outer(risk[cases], risk[controls], '==')
  pair_weights <- outer(weight[cases], weight[controls])
  sum(comparison * pair_weights) / sum(pair_weights)
}

score_predictions <- function(event, risk, weight) {
  if (any(!is.finite(risk)) || any(risk < 0 | risk > 1)) stop('Invalid risk probability')
  c(auc = weighted_auc(event, risk, weight),
    brier = mean(weight * (event - risk)^2))
}

make_folds <- function(d, seed, k = 5L) {
  set.seed(seed)
  result <- integer(nrow(d))
  for (status in 0:1) {
    ids <- which(d$DEATH_EVENT == status)
    result[ids] <- sample(rep(seq_len(k), length.out = length(ids)))
  }
  result
}

cross_validate <- function(d, seed, horizons = c(30, 90, 180)) {
  folds <- make_folds(d, seed)
  rows <- list(); index <- 0L
  for (fold in 1:5) {
    training <- d[folds != fold, ]; testing <- d[folds == fold, ]
    fits <- list(clinical = fit_cox(training, 'clinical'),
                 demographic = fit_cox(training, 'demographic'))
    km <- survfit(Surv(time, DEATH_EVENT) ~ 1, data = training)
    for (horizon in horizons) {
      weights <- ipcw_weights(training, testing, horizon)
      for (name in c(names(fits), 'kaplan_meier')) {
        risk <- if (name == 'kaplan_meier')
          rep(1 - step_at(km$time, km$surv, horizon), nrow(testing)) else
          predict_risk(fits[[name]], testing, horizon)
        index <- index + 1L
        rows[[index]] <- data.frame(record_id = testing$record_id,
          fold = fold, horizon_days = horizon, model = name, time = testing$time,
          death_event = testing$DEATH_EVENT, event_by_horizon = weights$event,
          ipcw = weights$weight, risk = risk, g_horizon = weights$g_horizon)
      }
    }
  }
  output <- do.call(rbind, rows)
  output[order(output$horizon_days, output$model, output$record_id), ]
}

summarize_predictions <- function(predictions) {
  groups <- split(predictions, interaction(predictions$model, predictions$horizon_days, drop = TRUE))
  do.call(rbind, lapply(groups, function(x) {
    value <- score_predictions(x$event_by_horizon, x$risk, x$ipcw)
    data.frame(model = x$model[[1]], horizon_days = x$horizon_days[[1]],
      n = nrow(x), known_cases = sum(x$event_by_horizon),
      known_controls = sum(x$time > x$horizon_days),
      early_censored = sum(x$ipcw == 0), min_g = min(x$g_horizon),
      # A constant-within-fold benchmark has no useful patient discrimination.
      auc = if (x$model[[1]] == 'kaplan_meier') NA_real_ else value[['auc']],
      brier = value[['brier']])
  }))
}

bootstrap_primary <- function(predictions, replicates = 500L) {
  # Conditional intervals resample saved OOF predictions, without model refits.
  models <- c('clinical', 'demographic', 'kaplan_meier')
  tables <- lapply(models, function(name) {
    x <- predictions[predictions$model == name & predictions$horizon_days == 90, ]
    x[order(x$record_id), ]
  })
  set.seed(14014)
  draws <- matrix(NA_real_, replicates, 3L)
  for (i in seq_len(replicates)) {
    ids <- sample(seq_len(nrow(tables[[1]])), replace = TRUE)
    scores <- lapply(tables, function(x) score_predictions(x$event_by_horizon[ids], x$risk[ids], x$ipcw[ids]))
    draws[i, ] <- c(scores[[1]][['auc']], scores[[1]][['brier']],
                    scores[[1]][['brier']] - scores[[3]][['brier']])
  }
  clinical <- score_predictions(tables[[1]]$event_by_horizon, tables[[1]]$risk, tables[[1]]$ipcw)
  km <- score_predictions(tables[[3]]$event_by_horizon, tables[[3]]$risk, tables[[3]]$ipcw)
  data.frame(metric = c('clinical_auc_90', 'clinical_brier_90', 'brier_difference_clinical_minus_km'),
    estimate = c(clinical[['auc']], clinical[['brier']], clinical[['brier']] - km[['brier']]),
    lower95 = apply(draws, 2, quantile, .025, na.rm = TRUE, names = FALSE),
    upper95 = apply(draws, 2, quantile, .975, na.rm = TRUE, names = FALSE),
    bootstrap_replicates = replicates)
}
