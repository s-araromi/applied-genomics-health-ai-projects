#!/usr/bin/env Rscript
source('R/survival_methods.R')
passed <- 0L
check <- function(name, code) {
  force(code); passed <<- passed + 1L
  cat(sprintf('ok %02d - %s\n', passed, name))
}
d <- load_records('data/heart_failure_clinical_records_dataset.csv')
check('authentic source dimensions and event counts', {
  stopifnot(nrow(d) == 299L, sum(d$DEATH_EVENT) == 96L, sum(1-d$DEATH_EVENT) == 203L)
})
check('follow-up horizon coverage', {
  stopifnot(min(d$time) == 4, max(d$time) == 285,
            sum(d$DEATH_EVENT == 1 & d$time <= 90) == 69L,
            sum(d$DEATH_EVENT == 0 & d$time <= 90) == 45L)
})
check('stable source-row identity', stopifnot(identical(d$record_id, 1:299)))
check('outcome variables excluded from predictor terms', {
  rhs <- attr(terms(model_formula('clinical')), 'term.labels')
  stopifnot(length(rhs) == 5L, !'time' %in% rhs, !'DEATH_EVENT' %in% rhs)
})
check('clinically interpretable scaling', {
  stopifnot(max(abs(d$age10 * 10 + 60 - d$age)) < 1e-12,
            max(abs(2^d$log2_creatinine - d$serum_creatinine)) < 1e-12)
})
folds <- make_folds(d,14014)
check('stratified five-fold event balance', {
  stopifnot(all(folds %in% 1:5), diff(range(table(folds[d$DEATH_EVENT == 1]))) <= 1L)
})
fit <- fit_cox(d)
check('finite model coefficients', stopifnot(length(coef(fit)) == 5L, all(is.finite(coef(fit)))))
p30 <- predict_risk(fit, d, 30); p90 <- predict_risk(fit, d, 90)
check('risk horizon monotonicity and probability bounds', {
  stopifnot(all(p30 >= 0 & p90 <= 1), all(p30 <= p90))
})
check('baseline-hazard risk agrees with survival package curves', {
  curves <- survfit(fit, newdata = d[1:4, ])
  risks <- 1 - summary(curves, times = 90)$surv[1, ]
  stopifnot(max(abs(risks - p90[1:4])) < 1e-10)
})
w <- ipcw_weights(d, d, 90)
check('early-censored records receive zero scoring weight', {
  stopifnot(sum(w$weight == 0) == 45L, all(w$weight[d$time > 90] > 0))
})
check('censoring survival independently reconciles with risk-set products', {
  censor_times <- sort(unique(d$time[d$DEATH_EVENT == 0]))
  factor <- vapply(censor_times, function(t) 1 - sum(d$time == t & d$DEATH_EVENT == 0) / sum(d$time >= t), numeric(1))
  g <- cumprod(factor)
  manual <- step_at(censor_times, g, d$time, left = TRUE)
  events <- d$DEATH_EVENT == 1 & d$time <= 90
  stopifnot(max(abs(w$weight[events] - 1/manual[events])) < 1e-10)
})
check('event-time left limit precedes same-day censoring', {
  censor <- survfit(Surv(time, 1-DEATH_EVENT) ~ 1, data = d)
  before <- step_at(censor$time,censor$surv,d$time,left=TRUE)
  after <- step_at(censor$time,censor$surv,d$time,left=FALSE)
  stopifnot(all(before >= after), any(before > after))
})
check('IPCW AUC matches explicit weighted pair enumeration', {
  cases <- which(w$event == 1); controls <- which(d$time > 90)
  numerator <- denominator <- 0
  for (i in cases) for (j in controls) {
    z <- w$weight[i]*w$weight[j]
    numerator <- numerator + z * ((p90[i] > p90[j]) + .5*(p90[i] == p90[j]))
    denominator <- denominator + z
  }
  stopifnot(abs(weighted_auc(w$event,p90,w$weight) - numerator/denominator) < 1e-10)
})
check('Brier score uses original sample denominator', {
  score <- score_predictions(w$event,p90,w$weight)
  stopifnot(abs(score[['brier']] - sum(w$weight*(w$event-p90)^2)/nrow(d)) < 1e-12)
})
saved <- read.csv('outputs/oof_predictions.csv')
check('one held-out prediction per model horizon and patient', {
  stopifnot(nrow(saved) == 299L*3L*3L,
            !anyDuplicated(saved[c('record_id','model','horizon_days')]))
})
check('training-only censoring estimates vary across folds', {
  x <- saved[saved$horizon_days == 90 & saved$model == 'clinical', ]
  stopifnot(length(unique(x$g_horizon)) == 5L, min(x$g_horizon) > .05)
})
check('saved performance reconciles with saved predictions', {
  observed <- summarize_predictions(saved)
  reported <- read.csv('outputs/performance_by_horizon.csv')
  stopifnot(max(abs(observed$brier-reported$brier)) < 1e-12,
            max(abs(observed$auc-reported$auc),na.rm=TRUE) < 1e-12)
})
check('repeated validation has complete coverage', {
  repeated <- read.csv('outputs/repeated_validation.csv')
  stopifnot(nrow(repeated) == 45L, all(table(repeated$repeat_id) == 9L))
})
check('confidence intervals and model diagnostics are recorded', {
  intervals <- read.csv('outputs/conditional_bootstrap.csv')
  diagnostics <- read.csv('outputs/proportional_hazards.csv')
  stopifnot(nrow(intervals) == 3L, all(intervals$bootstrap_replicates == 500),
            all(intervals$lower95 <= intervals$estimate), all(intervals$upper95 >= intervals$estimate),
            'GLOBAL' %in% diagnostics$term)
})
check('clean cross-validation reproduces saved risks and assignments', {
  rerun <- cross_validate(d,14014)
  stopifnot(identical(rerun$record_id,saved$record_id),
            max(abs(rerun$risk-saved$risk)) < 1e-10,
            all(rerun$fold == saved$fold))
})
cat(sprintf('\n%d tests passed using authentic UCI records.\n', passed))
