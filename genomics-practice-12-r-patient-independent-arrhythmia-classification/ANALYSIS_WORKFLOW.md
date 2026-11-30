# Project 12 analysis workflow

## Analytical scope

Project 12 evaluates whether four explainable ECG timing and morphology
features can distinguish ventricular beats from eligible non-ventricular beats
in held-out MIT-BIH records. The workflow separates source reconstruction,
feature derivation, model development, locked evaluation, and output
verification.

## Data flow

1. `retrieve_source_data.py` reads `data/source_manifest.csv`.
2. Each versioned PhysioNet `.hea`, `.dat`, and `.atr` file is downloaded to a
   temporary path and accepted only after byte-size and SHA-256 verification.
3. `R/wfdb_io.R` parses two-channel WFDB format 212 and the binary annotation
   stream.
4. `R/feature_engineering.R` maps expert labels, selects MLII, converts ADC
   values to millivolts, and derives beat-level features.
5. `build_features.R` reconstructs the 100,645-row feature table from the 44
   pinned records.
6. `analyze_arrhythmia.R` fits the grouped-validation models and writes all
   analytical outputs.
7. `tests/test_project12.R` verifies source identities, authentic parser
   fixtures, endpoint counts, leakage controls, metric calculations, and saved
   outputs.

## Record selection and partitioning

The source database contains 48 records from 47 subjects. Four paced-dominant
records (102, 104, 107, and 217) were excluded before modelling. The remaining
44 records follow the established interpatient train/test grouping, except
record 202 was moved into training because PhysioNet identifies records 201 and
202 as the same subject.

The final partitions are fixed in `data/record_partitions.csv`:

- 23 training records;
- 21 locked test records.

The test records do not participate in clipping limits, centring, scaling,
model fitting, grouped-fold construction, or threshold selection.

## WFDB decoding and source validation

The R reader supports the exact source profile used here:

- two signals;
- 360 Hz sampling;
- WFDB format 212;
- ADC gain and zero parsed from each header;
- expert reference annotations from `.atr` files.

Format 212 packs two signed 12-bit channel samples into three bytes. The reader
decodes the two values, applies two's-complement correction, and converts the
selected MLII channel to millivolts. Annotation parsing handles ordinary sample
differences, long SKIP intervals, and auxiliary metadata fields.

Tests use a genuine ten-second prefix of record 100 plus its original header
and complete annotation file. An independent WFDB 4.2.0 pass matched the R
feature values for record 100 to floating-point precision and reconciled every
row in the complete derived table.

## Endpoint construction

Expert symbols are mapped to AAMI-style classes:

| Analytical class | Included symbols | Binary endpoint |
| --- | --- | --- |
| N | N, L, R, e, j | 0 |
| S | A, a, J, S | 0 |
| V | V, E, r | 1 |
| F | F | excluded |
| Q | /, f, Q, ? | excluded |

Fusion and paced/unclassifiable beats remain in class-count and source-QC
outputs but are not forced into either binary class. The verified binary table
contains 52,688 training plus 47,140 test beats, or **99,828** eligible rows;
817 excluded rows bring the complete feature table to 100,645.

## Feature engineering

RR intervals are calculated from consecutive mapped beat annotations. The local
reference is the median of up to five previous RR intervals.

The four model features are:

1. `prematurity_ratio`: previous RR divided by the local RR median;
2. `pause_ratio`: next RR divided by the local RR median;
3. `qrs_proxy_ms`: contiguous width around the maximum absolute QRS-window
   deflection above 20% of its peak, with a 0.02 mV minimum threshold;
4. `amplitude_range_mv`: peak-to-peak range in a -120 ms to +120 ms window.

Baseline voltage is the median of flanking -250 to -180 ms and +180 to +250 ms
segments. Additional waveform summaries are preserved in the feature table for
audit but were not used by the prespecified primary model.

## Modelling and leakage controls

Continuous predictors are clipped to the 0.5th and 99.5th percentiles, centred,
and scaled. Every preprocessing parameter is learned from the relevant training
partition only.

Five folds are formed at record level and balanced greedily by ventricular-beat
count. Each training record belongs to one fold. Out-of-fold probabilities are
used to select the F1-maximising decision threshold. The final logistic model
is then fitted to all 23 training records and applied once to the 21 locked
test records.

Two prespecified ablations quantify information contribution:

- RR timing only;
- morphology only.

An out-of-fold Platt calibrator is treated as a sensitivity analysis, not as the
primary model. It worsened the held-out Brier score and was retained as evidence
that calibration adjustments do not necessarily transfer across records.

## Performance estimation

Primary discrimination and probability metrics are:

- AUROC;
- average precision, which is more informative than AUROC under class
  imbalance;
- Brier score.

Threshold-dependent metrics are sensitivity, specificity, precision, F1, and
the confusion-matrix counts. Calibration intercept and slope are estimated on
the held-out predictions for descriptive assessment.

Uncertainty is estimated by resampling the 21 test records with replacement
1,000 times using seed 12012. This keeps within-record beat dependence intact.
Percentile 95% intervals use R quantile type 8.

## Verified results

The locked evaluation included 47,140 eligible beats, of which 3,200 were
ventricular. The combined model achieved AUROC 0.992, average precision 0.948,
and Brier score 0.0121. At the training-selected threshold of 0.336, sensitivity
was 0.882, specificity 0.990, precision 0.868, and F1 0.875.

Record-clustered uncertainty is stored in
`outputs/cluster_bootstrap_intervals.csv`. Record-level error variation is
stored in `outputs/record_performance.csv` and should be reviewed alongside the
pooled metrics.

## Output verification

The automated tests verify:

- exact manifest coverage for 132 authoritative source files;
- the active, open, ODC-By-licensed reference assessment;
- genuine WFDB byte and annotation decoding;
- 44-record partition coverage and same-subject grouping;
- 100,645 feature rows and class reconciliation;
- training-only preprocessing and record-grouped folds;
- exact small-example AUROC and average-precision calculations;
- reconciliation of saved predictions with reported performance;
- bootstrap interval structure, model ablations, figures, and report.

## Reproduction commands

Offline analysis from the bundled genuine derived table:

```bash
Rscript --vanilla tests/test_project12.R
Rscript --vanilla analyze_arrhythmia.R
```

Full source reconstruction:

```bash
python3 retrieve_source_data.py
Rscript --vanilla build_features.R data/raw data/beat_features_rebuilt.csv.gz
```

The complete reconstruction downloads approximately 83 MB. Files with an
unexpected identity are refused unless `--replace-invalid` is explicitly used.

## Scientific limitations

This is beat classification after expert beat localisation, not end-to-end beat
detection. The recordings are historical, the database is deliberately
enriched for arrhythmias, and the test set comes from the same source database
as training. Strong benchmark discrimination therefore does not establish
cross-device robustness, contemporary clinical validity, safety, or patient
benefit. The QRS-width feature is a signal-processing proxy and must not be
substituted for a clinician-measured interval.
