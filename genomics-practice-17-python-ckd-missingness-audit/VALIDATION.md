# Project 17 validation record

Status: executed and validated on 7 December 2026.

The authoritative UCI dataset page, metadata API and CSV were active; no
withdrawal/suppression notice was observed. Dataset 336 is publicly licensed
CC BY 4.0. Retrieval matched the pinned CSV hash and retained all 400 rows.

Python 3.12.14 executed NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0,
scikit-learn 1.8.0, Matplotlib 3.10.8, joblib 1.5.3 and threadpoolctl 3.6.0.
Single BLAS/OpenMP threads were used for reproducibility. Mac execution is
unverified; these are the actual Linux-run versions.

The full two-repeat nested analysis executed: 10 outer partitions, four models,
3,200 held-out probabilities and explicit inner/calibration memberships.
All 14 automated tests passed. Independent rank-based AUROC, direct Brier and
log-loss calculations agreed with eight repeat/model summaries. Source/code/
configuration/output hashes and every nested split containment check passed.

A clean temporary copy was forced to rerun the full analysis. Numerical CSV
outputs reproduced byte-for-byte in the same environment. Cached reuse,
read-only planning, changed-source refusal and corrupted/extra-output refusal
were checked. Authentic online retrieval reproduced the bundled source hash.
The four-panel PNG was visually inspected for readable labels and consistency
with the numerical results.

Mean AUROC was 0.988 for values and 0.771 for missingness alone. The latter
result flagged source collection patterns as informative; it did not establish
a clinical mechanism or invalidate the value model by itself. No external
cohort, prospective study, verified diagnostic reference or deployed model
was evaluated. Conditional intervals omit retraining/population-shift uncertainty.
