# Project 14 analysis workflow

## Data and analytical scope

The project used the complete original CSV in UCI dataset 519. The binary
DEATH_EVENT field and follow-up time define a right-censored survival endpoint.
The deposited archive has no formal version number, so the exact retrieval
snapshot is identified with hashes, byte sizes and access date.

The primary question is prediction of recorded death by 90 days from five
prespecified patient variables. It is an internal prediction assessment rather
than a treatment-effect analysis.

## Data flow

Original UCI archive -> SHA-256 verification -> original CSV -> MD5/schema
validation in R -> fixed clinical transformations -> stratified folds ->
training Cox/Kaplan–Meier models and censoring survival -> held-out predictions
and weights -> performance -> repeated folds, conditional bootstrap, diagnostics
and descriptive calibration -> CSV results and report.

retrieve_data.py verifies existing source bytes or reconstructs the identical
CSV from the authoritative ZIP. It refuses a mismatched existing source.
R/survival_methods.R implements reusable analytical functions.
analyze_survival.R orchestrates the analysis and output generation.
tests/test_survival.R validates the mathematical and data-flow invariants.

## Cohort checks

Expected counts are 299 records, 96 deaths and 203 censorings. There are no
missing source values and follow-up spans 4–285 days. Source row numbers are
preserved as generated record_id values. They do not identify patients outside
this file.

At day 90, 69 deaths have been observed, 185 patients remain observed beyond the
horizon, and 45 have been censored by the horizon. The latter have an unknown
90-day endpoint and are assigned zero horizon-scoring weight, not a survival
label.

## Predictor specification and model fitting

No feature search or hyperparameter selection was performed. The clinical model
contains age, source sex coding, ejection fraction, log2 serum creatinine and
serum sodium. The fixed centring constants merely define interpretable units
and do not use cohort outcome information.

The formula is:
Surv(time, DEATH_EVENT) ~ age10 + sex + ef5 + log2_creatinine + sodium5.

age10=(age-60)/10; ef5=(ejection_fraction-35)/5;
sodium5=(serum_sodium-135)/5. The demographic model includes only age10 and sex.
Cox fitting uses Efron's tied-event method and fails on singular/nonfinite
coefficients.

Absolute risk is 1-exp[-H0(h)*exp(lp)] using basehaz(centered=FALSE) and a linear
predictor referenced to zero. Tests compare these predictions with survival's
survfit curves to prevent baseline-centering inconsistencies.

## Internal validation

Five stratified folds use seed 14014. Every patient is omitted from all model
and censoring-distribution fitting used for that patient's predictions.
Stratification uses recorded death status only. Fixed transformations are
prespecified and require no training-fitted scaling.

The primary horizon is 90 days. Additional horizons are 30 and 180 days.
All predictions retain source-row index, fold and horizon. Five validation
repeats use seeds 14014 through 14018. Repeat 1 is primary; later repeats are
sensitivity checks. Metrics are computed within each complete out-of-fold
prediction set, not averaged across patient repeats as independent observations.

## Censoring weights

Let G(t) be the probability of remaining uncensored through t, estimated by a
reverse Kaplan–Meier model on the training records.

- An observed death at time T <= h receives weight 1/G(T-).
- A record observed beyond h receives weight 1/G(h).
- A record censored at or before h receives weight zero.

The left limit at an event is essential when death and censoring times coincide.
Tests independently reproduce G by multiplying risk-set survival factors.
No weights are truncated. Scoring fails if G(h)<0.05 or an event weight is
undefined. The minimum fold-specific G is recorded by horizon; it is 0.790 at
90 days and approximately 0.500 at 180 days.

## Horizon-specific metrics

The IPCW Brier score is the sum of weighted squared errors divided by the
original validation sample size, including records with zero weights in the
denominator. Renormalizing by the sum of weights would define a different
estimator and is not done.

The cumulative/dynamic AUC compares observed events by the horizon with patients
observed beyond the horizon. Every case/control pair is weighted by the product
of its patient weights; risk ties contribute one half.

The Kaplan–Meier benchmark is constant within each fold. Its Brier score is
reported, but a pooled AUC is left NA: small between-fold baseline differences
do not represent useful within-fold patient discrimination.

## Uncertainty and comparisons

Five hundred paired patient bootstrap samples resample saved primary
out-of-fold rows and their fixed weights. The same sampled patients are used
for the clinical and Kaplan–Meier Brier difference. Percentile limits are
2.5% and 97.5%, using R's default quantile type 7.

These intervals condition on fitted models, fold assignments and estimated
censoring distributions; they are not a full bootstrap of the development
procedure. They may understate uncertainty. A negative Brier difference favours
the clinical model. Its interval includes zero.

## Associations and diagnostics

A clinical model fitted to all records supplies adjusted hazard ratios and
Wald intervals. This model is distinct from the models used for held-out
performance. Association estimates are observational.

cox.zph uses the Kaplan–Meier time transform to test scaled Schoenfeld-residual
patterns. The global p-value is approximately 0.23, while ejection fraction is
approximately 0.06. Limited sample size and near-threshold findings mean a
non-significant test does not validate proportional hazards.

For descriptive calibration, the 299 primary 90-day predictions are ranked
into groups of 100, 100 and 99. Mean risk is compared with each group's
Kaplan–Meier event probability. These are exploratory summaries without
independent calibration validation.

## Verified outputs

The nine numerical CSV files contain patient predictions, horizon metrics,
repeated metrics, bootstrap intervals, coefficients, PH diagnostics,
Kaplan–Meier risk sets, calibration groups and cohort QC. The primary 90-day
clinical AUC is 0.6923 and Brier score 0.1662. Benchmark Brier is 0.1815.
The paired difference is -0.0153, with conditional interval -0.0348 to 0.0052.

A separate clean analysis reproduced all nine numerical CSV files byte-for-byte
under R 4.6.0 WebAssembly with survival 3.8-12. The SVG was rendered to PNG and
visually inspected. Session information is retained.

## Reproduction

Run commands from the project directory:

```bash
Rscript --vanilla setup.R
Rscript --vanilla analyze_survival.R
Rscript --vanilla tests/test_survival.R
```

For a clean additional output directory:

```bash
Rscript --vanilla analyze_survival.R rerun_outputs
```

setup.R checks R and the installed survival version. Its installation step
requires network access if survival is absent. The main analysis uses the
bundled CSV without network access. Optional retrieval uses Python 3.10+ and
only the standard library.

The main R script regenerates the SVG. The bundled PNG was converted from this
SVG using CairoSVG 2.8.2; it is a convenience rendering rather than an additional
analytical result. Reproduction on native R/macOS is expected but was not
executed in the delivery environment.

## Automated validation

Twenty tests cover authentic file identity and cohort counts; follow-up;
source-row alignment; exclusion of outcome variables from predictors; clinical
scaling; stratified folds; coefficient finiteness; horizon monotonicity;
agreement with survival's curve predictions; censoring-weight membership;
independent risk-set products; tied-time left limits; independently enumerated
AUC; Brier denominator; prediction coverage; training-only G values;
performance reconciliation; repeated validation coverage; uncertainty and
diagnostics; and full primary cross-validation reproduction.

## Limitations and scientific next steps

A full development bootstrap would incorporate fitting variation. External
temporal or geographic validation would test transportability. Nonlinear effects,
time-varying coefficients, informative censoring and measurement timing need
further investigation before any clinical application. The current data cannot
support treatment-effect estimation or individual clinical advice.
