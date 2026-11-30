# Patient-independent arrhythmia classification report

The primary held-out evaluation contained 47,140 eligible beats from 21 records; 3,200 beats were ventricular.
Records 201 and 202, which come from the same person, were both retained in training and never split across evaluation partitions.

The combined four-feature logistic model achieved AUROC 0.992 and average precision 0.948.
At the threshold 0.336 selected only from out-of-fold training predictions, sensitivity was 0.882, specificity 0.990, precision 0.868, and F1 0.875.
The uncalibrated test Brier score was 0.0121; the OOF Platt sensitivity analysis produced 0.0146 and was not promoted to the primary model.

These results show discrimination within this historical curated database, not clinical deployment validity. The database intentionally over-represents clinically important arrhythmias, the waveform acquisition is historical, and the beat labels do not establish prospective patient benefit.
