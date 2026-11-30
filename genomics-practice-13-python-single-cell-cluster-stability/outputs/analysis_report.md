# Single-cell PBMC cluster stability report

The original 10x PBMC3k matrix contained 2,700 barcodes and 32,738 gene records.
Quality filters retained 2,638 cells. Thirty principal components of 2,000
selected genes explained 12.48% of the scaled feature variance.

The primary eight groups contained between 13 and 1,151 cells. Ten refits on
80% of cells had mean adjusted Rand index (ARI) 0.986 and minimum 0.963 against
the primary assignments. Mean ARI for cells omitted from cluster fitting was
0.987. Feature selection and PCA remained fixed in these comparisons.

Changing the PC count to 10 or 20 while retaining eight groups produced ARI
0.997 and 0.998. Changing the requested number of groups had a larger effect:
the complete parameter grid spanned ARI 0.639–1.000. These findings support
conditional repeatability of the eight-group partition, while leaving the
biological number of populations unresolved.

Marker patterns provide descriptive context for subsequent annotation. The
small groups, one-donor scope, historical reference, residual depth associations
and unmodelled doublets limit interpretation. Independent donors and external
annotation evidence are required before claims about cell types or biological
transportability.
