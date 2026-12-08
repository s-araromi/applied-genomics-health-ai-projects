# Project 17: Kidney-disease classification and missingness audit

## Project overview

This Python project evaluated retrospective CKD classification using genuine
UCI clinical records, with an explicit audit of information carried by missing
measurements. Group-aware nested validation, calibration, renal-marker ablation,
held-out feature importance and conditional uncertainty estimates were executed.
The workflow includes pinned retrieval, configuration, integrity receipts,
automated tests and a stakeholder report.

This extends the portfolio's predictive analyses by examining a data-collection
shortcut rather than treating a high classification score as clinical validation.

## Analytical question

How much discrimination was retained using only missingness indicators, and
how did that compare with numeric measurements and an analysis excluding blood
urea and serum creatinine?

## Biological or clinical context

The released outcome is a contemporaneous CKD/non-CKD label. This is not a
longitudinal kidney-outcome or early-detection study. Numeric measurements may
overlap the process used to assign the diagnosis; timing and adjudication are
not sufficiently documented to rule that out. The observed age range was 2–90
years, so an adult-only interpretation was inappropriate.

## Data source

[UCI Chronic Kidney Disease, dataset 336](https://archive.ics.uci.edu/dataset/336/chronic+kidney+disease),
Rubini, Soundarapandian and Eswaran (2015), DOI
[10.24432/C5G020](https://doi.org/10.24432/C5G020).
The analysis retained all **400 rows** from the authoritative
[CSV](https://archive.ics.uci.edu/static/public/336/data.csv).
The [metadata record](https://archive.ics.uci.edu/api/dataset?id=336) was saved
alongside it. The dataset page and exact CSV were active on **7 December 2026**;
no withdrawal or suppression notice was observed. This is a dataset release,
not a collection of versioned NCBI accessions.

Source SHA-256:
`0eeea8d17f5ad8792d854999d6ddf1602ec4e116616f6ccdfdaef0ba8109e694`.
The full released CSV is bundled unchanged. No alternate copy or invented rows
were substituted.

## Reference or data-quality assessment

The release had 24 predictors and one outcome. The declared numeric panel was
age, blood pressure, random blood glucose, urea, creatinine, sodium, potassium,
hemoglobin, packed cell volume, white blood cell count and red blood cell count.
The CSV names wbcc/rbcc were retained despite wc/rc wording elsewhere in the
provider documentation.

Two outcome strings contained literal tab escape suffixes; removing those
suffixes produced 250 CKD and 150 non-CKD labels. The original bytes remained
unchanged. There were no duplicate 24-predictor records. Source row numbers
were audit keys and never model inputs.

Of 400 records, 215 had a complete numeric panel and 185 had at least one missing
panel field. CKD prevalence differed: 87/215 (40.5%) versus 163/185 (88.1%).
This is a descriptive association, not an explanation of why measurements
were missing. Extremes including sodium 4.5 and potassium 47 were flagged in
the quality report and retained without unverifiable correction.

## Data usage

UCI specifies **CC BY 4.0** for this dataset. Attribution and direct links are
retained in [DATA_USAGE.md](DATA_USAGE.md). Derived outputs adapt the released
records through declared label normalization and analysis. No attempt was made
to identify individuals or link records to confidential clinical sources.

## Methods

Two seeded five-fold outer validations generated one held-out prediction per
record, model and repeat. Three-fold inner validation selected logistic
regularization using Brier loss. Median imputation and standardization were
fitted within each training partition. Three-fold sigmoid calibration was
then fitted within outer training only. All split memberships were exported.

Four prespecified models used the same outer partitions:

- Eleven numeric values, with training-fitted median imputation.
- The same panel excluding urea and creatinine.
- Eleven binary indicators of whether each panel value was missing.
- Training-set prevalence as a reference.

AUROC, average precision, Brier loss, log loss, sensitivity and specificity
were assessed. The classification threshold was fixed at 0.5. Native missingness
subgroups and held-out permutation importance were descriptive. No outer-test
performance was used to choose a winning model or tune thresholds.

## Results

Values below are means of the two repeat-level held-out evaluations.

| Model | AUROC | Brier loss | Sensitivity | Specificity |
| --- | ---: | ---: | ---: | ---: |
| Numeric values | 0.988 | 0.044 | 0.958 | 0.933 |
| Without urea/creatinine | 0.978 | 0.053 | 0.950 | 0.927 |
| Missingness only | 0.771 | 0.175 | 0.634 | 0.883 |
| Training prevalence | 0.500 | 0.234 | 1.000 | 0.000 |

The numeric-minus-missingness Brier difference was -0.1306, with a conditional
95% empirical-resampling interval of -0.1495 to -0.1123. Against the renal-marker
ablation, the difference was -0.00845 (-0.01376 to -0.00368). These intervals
conditioned on fitted held-out predictions and observed case mix; they did
not include model-retraining or external-cohort uncertainty.

In repeat 1, numeric-model specificity was 0.953 in complete-panel records and
0.773 in incomplete-panel records, with only 22 non-CKD records in the latter
group. Subgroup estimates were therefore imprecise. Hemoglobin, creatinine and
random glucose had the largest average held-out permutation Brier increases.

![Missingness, held-out discrimination, reliability and feature importance](outputs/audit.png)

## Interpretation

Values carried more predictive information than missingness alone, but the
missingness-only result showed substantial label information in the collection
pattern. It did not prove a specific collection mechanism or quantify how much
of the value model's performance came from that mechanism. Median imputation
can itself leave recognizable patterns even without explicit indicators.

High held-out performance within this small release does not establish
transportability, diagnosis before disease recognition, clinical utility or
causality. Removing two renal markers did not eliminate all diagnostic proxies.
The stakeholder decision was to retain a research benchmark and require an
independent, temporally characterized cohort before clinical evaluation.

## Output files

| File | Content |
| --- | --- |
| predictions.csv | All 3,200 held-out probabilities and audit keys |
| split_audit.csv | Outer, inner and calibration memberships |
| tuning.csv | Selected C per model and outer fold |
| fold_metrics.csv / repeat_metrics.csv | Held-out performance at both resolutions |
| subgroup_metrics.csv | Complete/incomplete panel results |
| conditional_intervals.csv | Paired conditional Brier-difference intervals |
| data_quality.csv / quality_summary.json | Missingness, extremes and row accounting |
| permutation_importance.csv | Fold-specific held-out Brier importance |
| audit.png | Four-panel analytical figure |
| STAKEHOLDER_REPORT.md | Findings, decision and qualifications |
| environment.json / receipt.json | Executed versions, input and output hashes |

All files listed above are under outputs/.

## Reproducibility

Executed with Python 3.12.14 and the exact versions in requirements.txt.
Python 3.12 is recommended. No additional R environment is required.

```bash
cd genomics-practice-17-python-ckd-missingness-audit
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run_pipeline.py --dry-run
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_pipeline.py --force
python -m unittest discover -s tests -v
python verify_results.py
python run_pipeline.py
```

The final ordinary run verifies matching output and runtime receipts rather
than retraining. Changed inputs, code, configuration or package versions require
inspection and explicit regeneration with --force. Optional retrieval:

```bash
python retrieve_data.py
```

Retrieval refuses changed source bytes and preserves existing data on failure.
[ANALYSIS_WORKFLOW.md](ANALYSIS_WORKFLOW.md) gives full methods and validation.
Native macOS execution remains unverified.

## Technical competencies demonstrated

- Source-pinned clinical-data ingestion and auditable normalization.
- Group-aware nested model selection and training-confined preprocessing.
- Probability calibration, comparator design and diagnostic-proxy ablation.
- Missingness-stratified evaluation and held-out feature explanation.
- Paired conditional uncertainty analysis and independent metric verification.
- Reproducible workflow automation, integrity checks and stakeholder reporting.

## Limitations

The data lack verified patient identifiers, recruitment detail, diagnostic
adjudication and predictor/outcome chronology. Duplicate-record grouping cannot
prove patient independence. The small mixed-age release has an artificial
case mix relative to many intended clinical settings. Missingness and measurement
extremes remain source-quality concerns. Two validation repeats are not
independent cohorts. Calibration curves use five bins and small subgroups;
Brier loss measures overall probability accuracy, not calibration alone.
Permutation importance is sensitive to correlated predictors and is not causal.
No genetic variables, external validation, fairness certification, deployed
model or clinical recommendation was produced.

## References

1. Rubini L, Soundarapandian P, Eswaran P (2015). Chronic Kidney Disease.
   UCI Machine Learning Repository. [DOI](https://doi.org/10.24432/C5G020).
2. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
3. Scikit-learn: [cross-validation](https://scikit-learn.org/1.8/modules/cross_validation.html)
   and [probability calibration](https://scikit-learn.org/1.8/modules/calibration.html).
