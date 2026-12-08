# Project 17 analysis workflow

## Status and data flow

Executed: authoritative CSV and metadata retrieval; hash verification; full
400-row analysis; nested validation; calibration; comparator/ablation analysis;
native-missingness subgroup assessment; held-out feature importance; conditional
uncertainty; automated tests; independent output verification.

Data flow: pinned CSV -> explicit outcome normalization -> declared numeric
panel and duplicate-record groups -> outer train/test partitions -> inner
selection and training-only calibration -> held-out probabilities -> metrics,
audit tables, figure and stakeholder report -> integrity receipt.

No external dataset, unverified prediction or fitted clinical service was
substituted. Native macOS execution and prospective or external clinical
validation remain unperformed.

## Source intake and scope

The authoritative UCI dataset 336 CSV SHA-256 was
0eeea8d17f5ad8792d854999d6ddf1602ec4e116616f6ccdfdaef0ba8109e694.
The file held 400 rows and 25 columns, including outcome. Source metadata,
direct URLs, status check date and hash are recorded in data/provenance.json.
The official CSV is a provider-distributed representation; it is not claimed
byte-identical to the older ARFF inside the RAR archive.

All rows were retained. The raw file was not edited. In memory, literal
backslash-t suffixes and surrounding whitespace were removed from outcome
strings; exactly two records changed. Only ckd/notckd were accepted.
Numeric conversion errors and infinities fail explicitly. No unrecognized
outcomes were silently dropped.

All 24 raw predictor columns, excluding outcome, defined duplicate-record
groups via stable pandas hashing. No exact duplicates were observed.
Source row IDs were sequential audit keys and never features.
These group checks cannot detect repeated people with different measurements.

Eleven numeric predictors were prespecified in analysis.py. wbcc/rbcc are the
provider CSV headers; alternate wc/rc abbreviations in provider prose were
not silently used. Categorical diagnostic variables were excluded. Values
including sodium 4.5, potassium 47 and creatinine 76 were retained and disclosed;
neither units nor replacement values were inferred. The data-quality table
records missing counts, class-specific missing fractions and observed extrema.

## Model and split design

config.json defines outer seeds 20261207 and 20261208, five outer folds,
three inner/calibration folds, C={0.01,0.1,1,10}, threshold 0.5,
ten importance permutations and 1,000 uncertainty resamples.

StratifiedGroupKFold kept duplicate groups together while approximating outcome
balance. Each record was in exactly one outer test fold per repeat.
Every inner and calibration row was mapped back to the original row ID in
split_audit.csv. Tests check disjointness and containment.

For each model and outer partition:

1. The inner three-fold search evaluated logistic pipelines by negative Brier
   loss. Every candidate refitted median imputation, standardization and
   L2-regularized logistic regression within each inner training partition.
2. The selected C defined the base estimator for sigmoid calibration using
   three other seeded folds, wholly within the outer training rows.
   Each calibration component fitted its own preprocessing and logistic model.
   The calibrated ensemble averaged its three component probabilities.
3. Only then were outer-test probabilities generated. No test labels were
   used for fitting, calibration, C selection or threshold setting.

Calibration cross-fitting is conditional on C selected from the whole outer
training set: calibration labels influenced that preceding hyperparameter
selection. This may affect calibration fitting, but the outer assessment
remains held out from the complete procedure.

The values model used eleven numeric fields; the ablation excluded urea and
creatinine. The missingness model used only binary is-missing indicators, not
measurement magnitudes. It still underwent training-confined scaling,
regularization selection and calibration. A DummyClassifier prior comparator
used the outer training outcome proportion. The same partitions served every
model. No oversampling, class weighting or outcome-dependent imputation occurred.

## Performance and uncertainty

Each repeat produced 400 held-out probabilities per model. Across two repeats
and four models there were 3,200 output rows. Repeat-level metrics pool the
fold-held-out probabilities within each repeat; the reported headline values
are means of these two metrics. Predictions were not averaged into an
unreported new ensemble for the headline performance.

Metrics were AUROC, average precision, Brier loss, log loss and sensitivity/
specificity at a prespecified 0.5 threshold. Brier equals mean squared probability
error. It is not a calibration-only statistic. Reliability diagrams used five
equal-width probability bins; small bins were not interpreted as precise.

Native complete-panel and incomplete-panel records were assessed without
manufacturing missing values. Their outcome mixes differed substantially,
so subgroup comparisons are descriptive and unadjusted for case mix.

The empirical bootstrap resampled original row IDs with replacement separately
within the observed two outcome classes. Both models and both repeats used
the same sampled IDs in each comparison. For each draw, the Brier difference
was averaged across repeats. Percentile 2.5/97.5% limits give conditional
intervals. Negative differences favor the numeric model.

These intervals condition on the fixed cross-validated predictions and observed
case counts. They omit retraining, split-selection, site and population-shift
uncertainty. They are not confidence limits for prospective clinical performance.
No hypothesis-test claims or multiplicity-adjusted model superiority were made.

## Explainability

Permutation importance evaluated only the primary values model on each outer
test fold. Ten independent permutations per feature measured Brier deterioration,
then means were summarized over the ten outer fits. This is a perturbation
diagnostic of observed data, not creation of a replacement clinical dataset.
Correlated variables can share or obscure importance; permutations may create
unusual combinations. No importance ranking was interpreted causally, and no
model revision was made after viewing the ranking.

## Executed results

Numeric values: mean repeat AUROC 0.98755; Brier 0.04445.
Missingness only: AUROC 0.77052; Brier 0.17505.
Without urea/creatinine: AUROC 0.97835; Brier 0.05290.
Training prevalence: AUROC 0.50000; Brier 0.234375.

Numeric-minus-missingness Brier difference was -0.130595
(conditional interval -0.149526 to -0.112283). The renal-marker-ablation
difference was -0.008450 (-0.013758 to -0.003681). These are exploratory
comparisons under one source's observed case mix.

There were 215 complete-panel records (87 CKD) and 185 incomplete-panel records
(163 CKD). The missingness classifier's complete-panel probabilities can differ
slightly across fitted folds even though within a fitted model all complete
indicator vectors are identical. Pooled complete-panel AUROC is therefore not
evidence that identical complete records have informative missingness differences.

The figure shows label-stratified missingness, repeat-1 held-out ROC and
reliability, and average held-out importance. Hemoglobin, creatinine and random
glucose ranked highest by Brier importance. Full precision is in the CSV files.

## Workflow automation and reproduction

Recommended environment: Python 3.12; exact pins in requirements.txt.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run_pipeline.py --dry-run
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_pipeline.py --force
python -m unittest discover -s tests -v
python verify_results.py
python run_pipeline.py
```

The dry run validates source/configuration without writing outputs.
Ordinary execution accepts an empty output directory or matching receipt.
Code, configuration, source/provenance hashes, Python version and package
versions form the workflow identity. Extra or modified output files invalidate
the receipt. --force explicitly regenerates output files after inspection.

Results are staged beside their destination. The receipt is removed before
publication and written last, so an interrupted replacement is not accepted as
a complete result. The workflow is not a multi-process transaction; run only
one writer at a time. --force removes files in the designated outputs directory,
so do not store unrelated work there.

Optional online reconstruction uses python retrieve_data.py. Download staging
is on the same filesystem; source-hash mismatch stops replacement. The small
full CSV is retrieved, not an unreferenced subset. Offline analysis requires
no network.

Numerical reproduction is expected within floating-point tolerance across
platforms. Exact byte equality was checked in the same executed environment;
BLAS, package or renderer changes can alter bytes. environment.json identifies
the executed runtime. The workflow exports probabilities and audits rather than
a deployable serialized estimator.

## Validation and limitations

Automated tests check genuine input identity, outcome normalization, feature
boundaries, native missingness, marker ablation, group disjointness, training-only
preprocessing, altered-source refusal, probability/coverage invariants, tuning,
subgroup accounting, receipt reuse, read-only behavior and corruption refusal.

verify_results.py independently recomputes AUROC using average ranks with ties,
Brier as a squared-error mean and log loss directly from exported probabilities.
It also verifies all nested split containment and hash receipts. This validates
exported metrics and partition design; it does not independently reimplement
the fitted logistic/calibration algorithm.

Missing patient identifiers, unclear diagnostic chronology, extremes and
nonrepresentative case mix limit scientific interpretation. No assay validation,
eGFR derivation, causal inference, fairness certification or external deployment
was performed. Follow-up requires independent, temporally documented data and
a verified diagnostic reference before clinical claims.
