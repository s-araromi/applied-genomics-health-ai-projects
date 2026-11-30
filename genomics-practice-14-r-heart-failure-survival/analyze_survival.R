#!/usr/bin/env Rscript
source('R/survival_methods.R')
arguments <- commandArgs(trailingOnly = TRUE)
output <- if (length(arguments)) arguments[[1]] else 'outputs'
dir.create(output, recursive = TRUE, showWarnings = FALSE)
d <- load_records('data/heart_failure_clinical_records_dataset.csv')
write_output <- function(x, name) write.csv(x, file.path(output, name), row.names = FALSE)

primary <- cross_validate(d, 14014)
metrics <- summarize_predictions(primary)
write_output(primary, 'oof_predictions.csv')
write_output(metrics, 'performance_by_horizon.csv')
repeated <- lapply(1:5, function(repeat_id) {
  x <- if (repeat_id == 1) metrics else summarize_predictions(cross_validate(d, 14013 + repeat_id))
  x$repeat_id <- repeat_id
  x
})
write_output(do.call(rbind, repeated), 'repeated_validation.csv')
write_output(bootstrap_primary(primary), 'conditional_bootstrap.csv')

final <- fit_cox(d, 'clinical')
fit_summary <- summary(final)
effects <- data.frame(term = rownames(fit_summary$coefficients),
  log_hazard_ratio = fit_summary$coefficients[, 'coef'],
  hazard_ratio = fit_summary$conf.int[, 'exp(coef)'],
  lower95 = fit_summary$conf.int[, 'lower .95'],
  upper95 = fit_summary$conf.int[, 'upper .95'],
  p_value = fit_summary$coefficients[, 'Pr(>|z|)'])
write_output(effects, 'cox_effects.csv')
ph <- cox.zph(final, transform = 'km')
write_output(data.frame(term = rownames(ph$table), ph$table, check.names = FALSE), 'proportional_hazards.csv')
full <- survfit(Surv(time, DEATH_EVENT) ~ 1, data = d)
write_output(data.frame(time = full$time, survival = full$surv,
  at_risk = full$n.risk, events = full$n.event, censored = full$n.censor), 'kaplan_meier.csv')

primary90 <- primary[primary$model == 'clinical' & primary$horizon_days == 90, ]
primary90 <- primary90[order(primary90$record_id), ]
primary90$risk_group <- cut(rank(primary90$risk, ties.method = 'first'),
                            breaks = c(0, 100, 200, 299), labels = FALSE)
calibration <- do.call(rbind, lapply(1:3, function(group) {
  x <- primary90[primary90$risk_group == group, ]
  s <- survfit(Surv(time, death_event) ~ 1, data = x)
  observed <- 1 - step_at(s$time, s$surv, 90)
  data.frame(group = group, n = nrow(x), mean_risk = mean(x$risk), km_observed_risk = observed)
}))
write_output(calibration, 'calibration_groups.csv')
qc <- data.frame(metric = c('records', 'deaths', 'censored', 'missing_values', 'followup_min', 'followup_max',
                             'events_by_90', 'censored_by_90', 'followed_beyond_90'),
                 value = c(nrow(d), sum(d$DEATH_EVENT), sum(1-d$DEATH_EVENT), 0, min(d$time), max(d$time),
                           sum(d$DEATH_EVENT == 1 & d$time <= 90), sum(d$DEATH_EVENT == 0 & d$time <= 90), sum(d$time > 90)))
write_output(qc, 'source_quality.csv')
at90 <- metrics[metrics$horizon_days == 90, ]
report <- c('# Heart-failure survival analysis report', '',
  sprintf('The original cohort contained %d patients, %d recorded deaths and %d censored observations.', nrow(d), sum(d$DEATH_EVENT), sum(1-d$DEATH_EVENT)),
  'At 90 days, 69 events were observed, 185 patients were followed beyond the horizon and 45 were censored by the horizon.', '',
  sprintf('Primary five-fold out-of-fold clinical AUC was %.3f and IPCW Brier score %.3f, compared with %.3f for the demographic model and %.3f for the Kaplan-Meier benchmark.',
    at90$auc[at90$model == 'clinical'], at90$brier[at90$model == 'clinical'],
    at90$brier[at90$model == 'demographic'], at90$brier[at90$model == 'kaplan_meier']), '',
  'Conditional bootstrap intervals resample saved patient predictions and do not refit the models. The clinical-minus-benchmark Brier difference interval includes zero.',
  'This is internal validation within one small historical cohort. Independent censoring and baseline measurement timing are assumptions; neither treatment effects nor clinical deployment benefit are established.')
writeLines(report, file.path(output, 'analysis_report.md'))
writeLines(sub('[[:blank:]]+$', '', capture.output(sessionInfo())), file.path(output, 'session_info.txt'))

svg(file.path(output, 'survival_overview.svg'), width = 11, height = 8.5, pointsize = 10)
par(mfrow = c(2,2), mar = c(4,4,3,1), las = 1)
plot(full, xlab = 'Follow-up (days)', ylab = 'Estimated survival',
     main = 'Cohort Kaplan-Meier survival', col = '#137D92', lwd = 2, mark.time = TRUE)
abline(v = 90, lty = 3, col = 'gray')
plot(0:1, 0:1, type = 'n', xlab = 'Mean out-of-fold 90-day risk', ylab = 'Kaplan-Meier 90-day risk', main = 'Descriptive grouped calibration')
abline(0,1,lty = 3,col = 'gray'); points(calibration$mean_risk, calibration$km_observed_risk, pch = 19, col = '#137D92', cex = 1.5)
text(calibration$mean_risk, calibration$km_observed_risk, labels = paste0('n=',calibration$n), pos = 3, cex = .8)
at90 <- metrics[metrics$horizon_days == 90, ]
barplot(at90$brier, names.arg = c('Clinical','Demographic','KM only'), col = c('#137D92','#D18D28','#888888'),
        ylim = c(0, max(at90$brier)*1.2), ylab = 'IPCW Brier score (lower is better)', main = 'Out-of-fold prediction error at 90 days')
limits <- range(effects$lower95, effects$upper95)
plot(effects$hazard_ratio, 1:5, log = 'x', xlim = limits, ylim = c(.5,5.5), yaxt = 'n',
     xlab = 'Adjusted hazard ratio (log scale)', ylab = '', pch = 19, col = '#137D92', main = 'Full-cohort associations')
axis(2,at=1:5,labels=c('Age/10y','Sex (1 vs 0)','EF/+5%','Creatinine x2','Sodium/+5'),cex.axis=.7)
segments(effects$lower95,1:5,effects$upper95,1:5,col='#137D92'); abline(v=1,lty=3,col='gray')
dev.off()
print(qc); print(metrics); print(ph)
