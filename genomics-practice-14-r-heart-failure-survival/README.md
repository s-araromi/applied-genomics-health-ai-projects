# Project 14: Censoring-Aware Heart-Failure Survival Analysis

## Project overview

This project evaluated an interpretable Cox survival model using public
heart-failure records. The analysis incorporated observed follow-up time,
right censoring, training-only censoring estimates, horizon-specific risk
predictions, repeated internal validation and model-assumption diagnostics.

## Analytical question

How well do age, sex, ejection fraction, serum creatinine and serum sodium
predict recorded mortality by 90 days when evaluated on patients omitted from
model fitting, and how does prediction error compare with simpler benchmarks?

## Clinical context

In clinical follow-up, an individual without an observed death may have been
followed for only a short period. Such an observation is right-censored: its
event-free time is known up to the last contact, while later status is unknown.
Treating every censored record as a survivor at a fixed horizon misclassifies
some unknown outcomes. This project used survival methods to retain the
available follow-up information.

## Data source

- [UCI Heart Failure Clinical Records, dataset 519](https://archive.ics.uci.edu/dataset/519/heart+failure+clinical+records).
- DOI: [10.24432/C5Z89R](https://doi.org/10.24432/C5Z89R).
- [Original downloadable archive](https://archive.ics.uci.edu/static/public/519/heart+failure+clinical+records.zip).
- Full deposited CSV: 299 records and 13 source columns; no analytical subset.
- The clinical cohort was collected in Faisalabad, Pakistan, in 2015.
- License: [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/).

UCI does not assign a semantic release number to this file. The exact snapshot
retrieved on 16 November 2026 is pinned by SHA-256 in
`data/source_manifest.json`. The original CSV is included unchanged.

## Reference or data-quality assessment

The UCI record and downloadable archive were active on **16 November 2026**,
with no withdrawal notice observed. The deposited file contains 299 records,
96 recorded deaths, 203 censored observations and no missing fields. Observed
follow-up ranges from 4 to 285 days.

The R loader verifies the exact original file with MD5, checks its schema and
clinical ranges, and preserves source-row order. Retrieval uses SHA-256 for both
the original archive and CSV. Generated row identifiers are source-row indices,
not supplied patient identifiers.

## Data usage

CC BY 4.0 permits reuse with attribution. Attribution to the dataset and
contributors is retained in `DATA_USAGE.md`. The project adds derived models,
predictions and reports. It introduces no new patient records or linked
identifiers. The measurements are observational; model coefficients cannot
identify treatment effects.

## Methods

The primary model was specified before evaluation:

`Surv(time, DEATH_EVENT) ~ age10 + sex + ef5 + log2_creatinine + sodium5`

Age is expressed per ten years, ejection fraction per five percentage points,
creatinine per doubling and sodium per five mEq/L. Sex retains its source 0/1
coding. Follow-up time enters only the survival outcome.

Five folds were stratified by recorded death status with seed 14014. Each
patient received a prediction from a model fitted without that patient.
The demographic comparator used age and sex; a Kaplan–Meier comparator used no
patient predictors. Censoring survival was estimated in each training fold.

The primary horizon was 90 days; 30 and 180 days were sensitivity horizons.
Inverse probability of censoring weighting (IPCW) adjusted Brier scores and
cumulative/dynamic AUC for unavailable horizon outcomes. Four additional
five-fold splits assessed sensitivity to fold assignment.

Five hundred patient bootstrap samples of the saved primary predictions gave
conditional intervals. These samples did not refit the models or censoring
distribution. Full-cohort hazard ratios, Schoenfeld-residual diagnostics and
grouped out-of-fold calibration were also recorded.

## Results

At 90 days there were 69 observed events, 185 patients followed beyond the
horizon and 45 patients censored at or before the horizon.

| Model | 90-day AUC | 90-day IPCW Brier score |
| --- | ---: | ---: |
| Clinical Cox model | 0.692 | 0.1662 |
| Age-and-sex Cox model | 0.639 | 0.1693 |
| Kaplan–Meier benchmark | Not applicable | 0.1815 |

The clinical AUC conditional 95% interval was **0.617–0.767**; its Brier interval
was **0.1393–0.1934**. The clinical-minus-Kaplan–Meier Brier difference was
**-0.0153**, with interval **-0.0348 to 0.0052**. The interval includes zero.

Clinical AUC ranged from 0.692 to 0.716 across five fold assignments.
At 30 and 180 days, clinical AUC was 0.705 and 0.723 respectively.

Full-cohort adjusted associations included a hazard ratio of 1.525 per ten
years of age, 0.810 per five percentage-point increase in ejection fraction,
and 1.855 per doubling of serum creatinine. These associations were fitted on
all records and are separate from the held-out prediction assessment.

The global proportional-hazards diagnostic had p=0.23; the ejection-fraction
term had p approximately 0.06. These tests do not prove proportional hazards.

## Interpretation

The clinical model had moderate internal discrimination. Its point estimate of
prediction error was lower than the benchmarks, but the conditional error
difference interval did not establish a clear advantage over the Kaplan–Meier
benchmark. The descriptive calibration groups showed some underprediction in
lower-risk groups and overprediction in the highest-risk group.

This result supports further evaluation of an interpretable survival model
within this dataset. It does not establish external transportability, causal
effects or clinical usefulness.

## Output files

All analytical outputs are in `outputs/`:

- `oof_predictions.csv`: patient row index, fold, horizon, model, risk and weights.
- `performance_by_horizon.csv`: nine model–horizon combinations.
- `repeated_validation.csv`: five complete validation splits.
- `conditional_bootstrap.csv`: conditional 90-day uncertainty and paired error difference.
- `cox_effects.csv`: adjusted full-cohort hazard ratios and Wald intervals.
- `proportional_hazards.csv`: term-specific and global diagnostics.
- `kaplan_meier.csv`: survival, risk sets, events and censoring counts.
- `calibration_groups.csv`: mean predicted and observed risk in three groups.
- `source_quality.csv`: reconciled source and horizon counts.
- `analysis_report.md`: concise findings and limitations.
- `survival_overview.svg` and `.png`: cohort, calibration, error and association plots.
- `session_info.txt` and `test_results.txt`: runtime and validation record.

## Reproducibility

Tested with R 4.6.0 and survival 3.8-12. R 4.4 or newer is required by the
validation dependency stack; the recorded environment is authoritative.

```bash
Rscript --vanilla setup.R
Rscript --vanilla tests/test_survival.R
Rscript --vanilla analyze_survival.R
```

The original CSV supports offline analysis. Optional independent retrieval:

```bash
python3 retrieve_data.py
```

The complete analysis and 20 tests passed. A second clean run reproduced every
one of the nine numerical CSV files byte-for-byte. Native execution on the
user's Mac remains to be performed. Detailed procedures are in
`ANALYSIS_WORKFLOW.md`.

## Technical competencies demonstrated

Time-to-event endpoint construction; Cox regression; tied-event handling;
clinical predictor transformations; training-only nuisance estimation;
cross-validation; cumulative/dynamic AUC; IPCW Brier scoring; paired conditional
bootstrap intervals; residual diagnostics; calibration assessment; public-data
provenance; testing and reproducible clinical reporting.

## Limitations

The cohort is small and historical, and treatment and measurement timing are
not fully represented in the deposited variables. Clinical predictors are
assumed available at the start of follow-up. The model uses linear log-hazard
effects and proportional hazards. Independent censoring is assumed by the Cox,
Kaplan–Meier and marginal IPCW analyses; informative loss to follow-up would
undermine those assumptions.

Internal random folds cannot establish performance in another hospital, period
or population. The bootstrap intervals condition on existing predictions,
folds and censoring weights, omitting model-fitting uncertainty. Repeated folds
reuse the same patients and are not independent replications. At 180 days,
107 records have been censored and weight stability is weaker than at 90 days.

Grouped calibration is descriptive and can hide individual miscalibration.
The outcome is the source's recorded death event; no cause-specific endpoint
was constructed. No deployment threshold, clinical decision rule or treatment
recommendation is justified.

## References

1. Heart Failure Clinical Records. UCI Machine Learning Repository; 2020.
   https://doi.org/10.24432/C5Z89R
2. Chicco D, Jurman G. Machine learning can predict survival of patients with
   heart failure from serum creatinine and ejection fraction alone. BMC Medical
   Informatics and Decision Making. 2020;20:16.
   https://doi.org/10.1186/s12911-020-1023-5
3. Therneau TM. survival: Survival Analysis, version 3.8-12.
   https://cran.r-project.org/package=survival
4. survival package reference manual: Cox models, survival curves and validation.
   https://cran.r-project.org/web/packages/survival/refman/survival.html
