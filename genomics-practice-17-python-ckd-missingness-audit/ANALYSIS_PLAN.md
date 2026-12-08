# Project 17 analysis plan

Configured before inspecting model performance. This exploratory analysis was
not registered as a clinical study.

Primary model: eleven numeric UCI fields, median imputation, standardization,
L2 logistic regression, C in {0.01,0.1,1,10}, inner Brier-score selection and
three-fold sigmoid calibration. Primary comparison: missingness-only indicators
for those same fields. Secondary comparators: exclude urea and creatinine,
and training-set prevalence.

Use two independently seeded five-fold outer partitions and three-fold inner
partitions, keeping duplicate-predictor groups together. Evaluate held-out
AUROC, average precision, Brier, log loss and sensitivity/specificity at a fixed
0.5 threshold. Report native complete/incomplete panel subgroups; do not create
hypothetical patient data. Examine held-out permutation importance descriptively.

Use 1,000 paired empirical row resamples, stratified by outcome, for conditional
Brier-difference intervals across repeats. These intervals exclude retraining
uncertainty. No model selection based on outer performance, external validation,
causal inference or clinical utility claim is planned.
