# Project 12: Patient-Independent Arrhythmia Classification

## Project overview

This project evaluates an interpretable ventricular-beat classifier on a
genuine, expert-annotated ECG dataset while preventing records from the same
person from appearing in both model development and held-out evaluation.

The analysis uses 44 records from the MIT-BIH Arrhythmia Database, extracts
four transparent timing and morphology features, selects a decision threshold
from grouped out-of-fold training predictions, and evaluates the locked model
on 21 held-out records. All primary modelling is implemented in base R.

## Analytical question

Can a small, explainable logistic-regression model distinguish ventricular
beats from eligible non-ventricular beats in held-out MIT-BIH records when
record identity is kept separate across development and evaluation?

## Biological and clinical context

Ventricular ectopic beats originate in the ventricles rather than following
the usual conduction pathway. They often differ from non-ventricular beats in
both timing and QRS morphology. Automated beat classification can support ECG
review, but benchmark discrimination does not establish diagnostic safety,
clinical benefit, or performance in contemporary populations.

## Data source

- **Dataset:** [MIT-BIH Arrhythmia Database](https://physionet.org/content/mitdb/1.0.0/)
- **Version:** 1.0.0
- **DOI:** [10.13026/C2F305](https://doi.org/10.13026/C2F305)
- **Authoritative host:** PhysioNet
- **Source scope:** 48 approximately half-hour, two-channel ambulatory ECG
  records from 47 subjects, sampled at 360 Hz, with expert-reviewed reference
  annotations
- **Analytical subset:** 44 named records; paced-dominant records 102, 104,
  107, and 217 were excluded
- **Pinned files:** the `.hea`, `.dat`, and `.atr` file for every included
  record, with URL, byte size, and SHA-256 identity in
  `data/source_manifest.csv`

The bundled `data/beat_features.csv.gz` contains features derived from these
genuine waveforms. It is not a simulated or replacement dataset.

## Reference and data-quality assessment

The versioned dataset page and individual files were active on **2 November
2026**. PhysioNet reports that two cardiologists independently reviewed the
beat annotations and resolved disagreements by consensus. It also states that
records 201 and 202 originate from the same subject; both were therefore kept
in training rather than split across model development and testing.

All 132 selected source files were retrieved from the versioned PhysioNet path
and pinned by SHA-256. An independent WFDB 4.2.0 reading pass reconciled the R
decoder and all 100,645 derived beat rows. The analysis uses the MLII lead in
every selected record.

## Data usage

PhysioNet makes this dataset openly accessible under the [Open Data Commons
Attribution License v1.0](https://opendatacommons.org/licenses/by/1-0/).
Attribution to the database creators and PhysioNet must be retained. The
project contains no names, contact details, or newly linked identifiers.
Additional terms and citations are recorded in `DATA_USAGE.md`.

## Methods

The 44-record subset follows the widely used interpatient record split, with
one deliberate correction: record 202 was moved into training so that it
remained with record 201 from the same person. This produced 23 training
records and 21 held-out test records.

Expert annotations were mapped to AAMI-style classes. Normal and
supraventricular beats formed the negative class; ventricular premature and
escape beats formed the positive class. Fusion and unclassifiable/paced classes
were retained in quality summaries but excluded from binary modelling.

Four prespecified features were used:

- previous RR interval relative to the local five-interval median;
- next RR interval relative to the same local median;
- a threshold-based QRS-width proxy;
- peak-to-peak QRS-window amplitude.

Feature clipping, centring, and scaling were learned only from training data.
Five grouped folds generated out-of-fold probabilities for threshold selection.
The final logistic model was fitted to all training records and evaluated once
on the held-out records. Uncertainty was estimated with 1,000 record-clustered
bootstrap samples. Timing-only and morphology-only models were evaluated as
prespecified ablations.

## Results

The feature table contained **100,645 beats**. The binary analysis included
**52,688 training beats** (3,807 ventricular) and **47,140 held-out beats**
(3,200 ventricular); 817 fusion or unclassifiable/paced beats were excluded
from binary modelling.

The combined four-feature model achieved:

- AUROC **0.992** (record-clustered 95% CI **0.985–0.997**);
- average precision **0.948** (95% CI **0.850–0.979**);
- Brier score **0.0121** (95% CI **0.0059–0.0185**).

At the **0.336** threshold selected entirely from out-of-fold training
predictions:

- sensitivity was **0.882** (95% CI **0.766–0.959**);
- specificity was **0.990** (95% CI **0.979–0.998**);
- precision was **0.868** (95% CI **0.626–0.970**);
- F1 was **0.875** (95% CI **0.710–0.939**).

Timing alone produced AUROC 0.943 and average precision 0.660; morphology alone
produced AUROC 0.977 and average precision 0.779. Their combination therefore
provided complementary information. The primary probabilities had calibration
intercept -0.006 and slope 1.392. An out-of-fold Platt-calibration sensitivity
analysis worsened the held-out Brier score from 0.0121 to 0.0146 and was not
promoted to the primary result.

## Interpretation

The classifier separated ventricular from eligible non-ventricular beats very
well within this curated historical database. Wider QRS morphology, a longer
post-beat pause, and a shorter pre-beat interval contributed in biologically
plausible directions. The ablations show that neither timing nor morphology
alone explains the complete result.

The result is a benchmark evaluation, not a clinical validation. The model has
not been tested prospectively, across acquisition systems, or against patient
outcomes. Its probabilities should not be interpreted as individual clinical
risk.

## Output files

- `outputs/analysis_summary.csv`: principal counts and performance estimates
- `outputs/model_comparison.csv`: timing, morphology, and combined ablations
- `outputs/cluster_bootstrap_intervals.csv`: record-clustered uncertainty
- `outputs/coefficient_summary.csv`: standardized transparent coefficients
- `outputs/record_performance.csv`: record-level error heterogeneity
- `outputs/calibration_comparison.csv`: primary and Platt sensitivity results
- `outputs/oof_predictions.csv.gz`: training out-of-fold predictions
- `outputs/test_predictions.csv.gz`: locked held-out predictions
- `outputs/arrhythmia_classification_overview.png` and `.svg`: performance,
  calibration, and coefficient figure
- `outputs/arrhythmia_classification_report.md`: concise stakeholder report

## Reproducibility

R 4.3 or newer is required. The verified analysis uses only base and recommended
R packages.

```bash
Rscript --vanilla tests/test_project12.R
Rscript --vanilla analyze_arrhythmia.R
```

The bundled genuine feature table supports offline reproduction. To reconstruct
it from the 132 pinned PhysioNet files (approximately 83 MB):

```bash
python3 retrieve_source_data.py
Rscript --vanilla build_features.R data/raw data/beat_features_rebuilt.csv.gz
```

Detailed data flow, leakage controls, validation logic, and output definitions
are documented in `ANALYSIS_WORKFLOW.md`.

## Technical competencies demonstrated

- WFDB format-212 waveform and binary annotation parsing in R
- versioned public-data retrieval with SHA-256 identity checks
- clinically motivated beat-level feature engineering
- subject- and record-aware data partitioning
- grouped cross-validation and training-only threshold selection
- interpretable logistic regression and feature ablation
- imbalanced-class metrics, calibration assessment, and Brier scoring
- record-clustered bootstrap confidence intervals
- automated tests, deterministic outputs, and stakeholder reporting

## Limitations

- The recordings were collected between 1975 and 1979 and may not represent
  contemporary devices, filtering, populations, or clinical workflows.
- Twenty-five source records were deliberately selected for uncommon or
  clinically important arrhythmias; the observed class proportions are not
  population prevalence estimates.
- The test set contains 21 records, so record-clustered intervals remain wide
  for threshold-dependent metrics.
- The analysis classifies annotated beats rather than detecting beats from an
  uninterrupted signal.
- Fusion and paced/unclassifiable beats were excluded from the binary endpoint.
- A single database cannot establish cross-database transportability.
- The QRS width is an algorithmic proxy, not a clinical interval measurement.
- Calibration slope above one indicates that the test probabilities were not
  perfectly calibrated despite strong discrimination.

## References

1. Moody G, Mark R. [MIT-BIH Arrhythmia Database, version
   1.0.0](https://physionet.org/content/mitdb/1.0.0/). PhysioNet; 2005.
   doi:10.13026/C2F305.
2. Moody GB, Mark RG. The impact of the MIT-BIH Arrhythmia Database. *IEEE Eng
   Med Biol Mag.* 2001;20(3):45–50. doi:10.1109/51.932724.
3. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet: Components of
   a new research resource for complex physiologic signals. *Circulation.*
   2000;101(23):e215–e220. doi:10.1161/01.CIR.101.23.e215.
4. Association for the Advancement of Medical Instrumentation. *ANSI/AAMI
   EC57:2012 Testing and Reporting Performance Results of Cardiac Rhythm and ST
   Segment Measurement Algorithms.*
