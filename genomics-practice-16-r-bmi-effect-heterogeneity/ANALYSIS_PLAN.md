# Project 16 analysis plan

Status: configured before numerical results were inspected; this is an exploratory
portfolio analysis, not a registered study protocol.

Primary question: how do allele-aligned BMI effect estimates differ between the
GIANT 2015 Men Only and Women Only releases in a bounded, source-order subset?

The selection rule is first 100,000 men rows and all matching women rows from
the entire women's release. No selection uses association strength. Exclude
duplicate IDs, missing matches, invalid b/SE/p/N, non-SNV or identical alleles,
palindromic pairs, and non-exact/non-swapped allele pairs.

The primary endpoint is the two-sided normal contrast at rho=0 with BH correction
over every eligible variant. Report nominal p<0.05 descriptively. Secondary
analyses vary error correlation to -0.10 and +0.10, require each stratum's N to
reach 80% of its own full-file maximum, and bound displayed-rounding uncertainty.
Keep alpha=0.05. Use fixed-effect pooling and two-group Q/I-squared only as
descriptive summaries, not as a substitute for the contrast.

The design cannot establish an independent locus count, genome-wide discovery,
causality, prediction, or clinical utility. Correlated variants, source-order
selection and imperfect covariance information constrain inference.
