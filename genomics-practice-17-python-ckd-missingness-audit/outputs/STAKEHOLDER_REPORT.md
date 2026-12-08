# Project 17 stakeholder report

Executed comparison: 400 genuine UCI records; ten outer validation folds across two repeats.

| Model | Mean repeat AUROC | Brier | Sensitivity | Specificity |
| --- | ---: | ---: | ---: | ---: |
| missingness_only | 0.771 | 0.175 | 0.634 | 0.883 |
| prevalence | 0.500 | 0.234 | 1.000 | 0.000 |
| values | 0.988 | 0.044 | 0.958 | 0.933 |
| without_urea_creatinine | 0.978 | 0.053 | 0.950 | 0.927 |

The missingness-only comparator tests whether collection patterns encode the released label. A strong result is a warning about transportability, not evidence that missing tests diagnose CKD. Laboratory markers may overlap the undisclosed diagnostic process.

Decision: research benchmark only. No deployment, screening recommendation or clinical prediction service. Independent, temporally documented cohorts and a verified diagnostic reference are required.
