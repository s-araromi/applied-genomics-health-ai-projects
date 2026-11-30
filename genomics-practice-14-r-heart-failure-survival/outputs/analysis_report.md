# Heart-failure survival analysis report

The original cohort contained 299 patients, 96 recorded deaths and 203 censored observations.
At 90 days, 69 events were observed, 185 patients were followed beyond the horizon and 45 were censored by the horizon.

Primary five-fold out-of-fold clinical AUC was 0.692 and IPCW Brier score 0.166, compared with 0.169 for the demographic model and 0.182 for the Kaplan-Meier benchmark.

Conditional bootstrap intervals resample saved patient predictions and do not refit the models. The clinical-minus-benchmark Brier difference interval includes zero.
This is internal validation within one small historical cohort. Independent censoring and baseline measurement timing are assumptions; neither treatment effects nor clinical deployment benefit are established.
