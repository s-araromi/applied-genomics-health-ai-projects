# Project 16: Sex-stratified BMI effect heterogeneity

## Project overview

This R analysis compared allele-aligned genetic association estimates between
the GIANT 2015 BMI Men Only and Women Only releases. It extended the summary-data
readiness assessment in Project 15 into a tested comparison of effects, with
multiple-testing adjustment, covariance and precision sensitivity, source
integrity checks, workflow receipts and a stakeholder report.

The executed primary analysis included **84,344 variants**. **None met BH
q < 0.05**. The genuine bounded subset and all numerical results are supplied.

## Analytical question

Within the disclosed source-order subset, how different were the published BMI
effect estimates between the provider's men and women strata, after aligning
effect alleles and accounting for uncertainty and multiple comparisons?

## Biological or clinical context

BMI is an anthropometric measure related to adiposity and health outcomes.
The original association analysis used adjusted, inverse-normal-transformed BMI
residuals. These estimates are on a transformed scale, not kg/m². A difference
between estimates does not by itself identify a biological mechanism, a causal
variant, or a clinically useful effect.

## Data source

[GIANT's active release page](https://giant-consortium.web.broadinstitute.org/index.php/GIANT_consortium_data_files)
links the exact [Men Only](https://giant-consortium.web.broadinstitute.org/images/7/7b/Men_SNP_gwas_mc_merge_nogc.tbl.uniq.gz)
and [Women Only](https://giant-consortium.web.broadinstitute.org/images/0/0d/Women_SNP_gwas_mc_merge_nogc.tbl.uniq.gz)
records under GWAS Anthropometric 2015 BMI Summary Statistics, associated with
[Locke et al. (2015)](https://doi.org/10.1038/nature14177).

The first **100,000 unchanged men records** were retained; the complete women's
file was scanned to retain **99,937 matching records**. The complete sources had
2,477,630 and 2,494,584 data rows, respectively. Selection used source order,
not p-values. It is neither random nor genome-wide. The manifest gives direct
URLs, complete-source and subset SHA-256 values, retrieval date and selection.

## Reference or data-quality assessment

The two files and provider dictionary were retrieved on **30 November 2026**;
the release page linked them with no observed withdrawal/suppression notice.
Exact source hashes pin this unversioned release. Historical rsIDs were joined
as released; their current dbSNP status was not re-annotated.

The provider dictionary defines first-allele effects on hg19 positive-strand
alleles. Palindromic A/T and C/G pairs were conservatively excluded because
study allele frequencies were unavailable. Exact pairs were accepted; reversed
allele order would require beta sign reversal. Every eligible observed pair
matched exactly. No strand-complement rescue, coordinate remapping or inferred
study frequency was used.

The paper describes European men/women secondary analyses and family-based
contributions. Individual cohort membership, classification and cross-stratum
error covariance cannot be independently established from these files.
The primary zero-covariance comparison is therefore conditional.

## Data usage

GIANT publicly releases summary results and requests citation of Locke et al.
No explicit CC license was asserted. [DATA_USAGE.md](DATA_USAGE.md) records
attribution, reuse qualifications and confidentiality safeguards.
Freq1.Hapmap contains reference frequencies, not study effect-allele frequencies.
No individual health data or reidentification was used.

## Methods

The pipeline validated input integrity and schema, joined by rsID, applied
exclusive exclusion categories, and aligned effect direction. It compared
effects using a two-sided normal contrast and Benjamini–Hochberg (BH)
adjustment over all 84,344 eligible variants. BH controls the expected false
discovery proportion under its statistical assumptions; correlated variants
and the subset design limit broad inference.

Secondary summaries included inverse-variance pooling, two-stratum Q and
I-squared, error-correlation scenarios, an N-coverage restriction, and
conservative intervals for the last displayed decimal place. Pooling was
descriptive. Provider p-values were preserved, not substituted for the contrast.
[ANALYSIS_WORKFLOW.md](ANALYSIS_WORKFLOW.md) specifies formulas and assumptions.

## Results

| Measure | Executed result |
| --- | ---: |
| Men subset rows | 100,000 |
| Matching women rows | 99,937 |
| Missing women matches | 63 |
| Palindromic exclusions | 15,593 |
| Eligible exact-allele pairs | 84,344 |
| Nominal contrast p < 0.05 | 2,329 |
| Primary BH q < 0.05 | 0 |
| BH q < 0.05 using conservative rounding p-values | 0 |
| Eligible variants reaching 80% of each full-file maximum N | 2,829 |

The smallest contrast p-value was **5.93546 × 10⁻⁵** at rs1033552:
men beta -0.0022, aligned women beta 0.0208; difference -0.0230
(ordinary 95% interval -0.03423 to -0.01177), BH q 0.99967.
This post-selection interval is unadjusted and does not establish a discovery.

| Assumed error correlation | Nominal p < 0.05, all eligible | BH signals, all eligible | BH signals, high coverage only |
| --- | ---: | ---: | ---: |
| -0.10 | 1,793 | 0 | 0 |
| 0 | 2,329 | 0 | 0 |
| +0.10 | 3,046 | 0 | 2 |

The two high-coverage, rho=+0.10 signals were rs10173073 and rs1033552
(q≈0.03969 within that 2,829-variant family). They depended on both a
restriction and an assumed covariance. Sensitivity families were adjusted
separately; this did not adjust for trying multiple scenarios.

![Effect comparison, contrast Q-Q, selected intervals and covariance sensitivity](outputs/comparison.svg)

## Interpretation

The primary analysis did not identify a variant meeting the specified
multiple-testing criterion. This is not evidence of identical effects or absence
of biological sex-related heterogeneity. The selected subset, dependence between
variants, transformed trait, uncertain covariance and displayed precision leave
substantial limits. The two conditional sensitivity signals remain exploratory
and require full-data analysis and independent replication.

## Output files

| File | Content |
| --- | --- |
| outputs/harmonization.csv | One audit row per selected men record; status and alignment |
| outputs/effect_comparison.csv | Every eligible contrast, BH q, precision bounds, coverage and descriptive pooling |
| outputs/summary.csv | Accounting and primary results |
| outputs/sensitivity.csv | Covariance scenarios and high-coverage comparisons |
| outputs/top_differences.csv | Twelve smallest nominal contrast p-values, without discovery claims |
| outputs/comparison.svg | Four-panel analytical figure |
| outputs/STAKEHOLDER_REPORT.md | Decision-oriented result and limitations |
| outputs/sessionInfo.txt | Executed R environment |
| outputs/receipt.csv | Input/code/configuration and declared-output MD5 receipt |

## Reproducibility

Requires **R >=4.3** with base/recommended packages and **Python >=3.10**
with its standard library. No package installation, API key or restricted
dataset is required for the offline workflow.

Run from this project directory:

```bash
Rscript --version
python3 --version
python3 retrieve_data.py --verify
Rscript run_pipeline.R --dry-run
Rscript run_pipeline.R --force
Rscript tests/test_analysis.R
Rscript tests/test_workflow.R
python3 -m unittest discover -s tests -v
python3 verify_results.py
Rscript run_pipeline.R
```

The supplied results were executed with **R 4.6.0 in webR**; numerical results
were independently checked with Python. Native R execution on the user's
computer remains unverified. The forced run executes the analysis locally;
a subsequent ordinary run validates the receipt and reuses matching outputs.
Stale or corrupted outputs are refused unless explicitly regenerated.

Optional authentic reconstruction downloads approximately 71 MB compressed:

```bash
python3 retrieve_data.py
```

Changed full-source or subset hashes stop reconstruction. No alternate dataset
is substituted. See [VALIDATION.md](VALIDATION.md) for verified checks and limits.

## Technical competencies demonstrated

- Pinned public-source retrieval and unchanged subset reconstruction.
- R joins, allele alignment, explicit exclusions and record-level audit trails.
- Effect contrasts, multiple testing, covariance and precision sensitivity.
- Numerical invariants and independent cross-language result verification.
- Configurable offline workflow, output integrity and controlled regeneration.
- Scientific visualization, stakeholder reporting and cautious interpretation.

## Limitations

This source-order subset cannot support full-genome conclusions. No individual
genotypes, current rsID mapping, LD reference, ancestry-specific validation,
variant coordinates or study allele frequencies were added. Related variants
cannot be counted as independent loci. Released N may be fractional; coverage
is a relative full-file criterion, not unique-participant verification. Stratum
normalization and cohort composition can affect apparent differences.
The rounding envelope assumes rounding to nearest at the displayed precision;
it cannot recover the provider's unrounded estimates or resolve genomic-control
details suggested ambiguously by the filename and general dictionary.
The supplied comparisons do not evaluate clinical utility or causal effects.

## References

1. Locke AE et al. (2015). Genetic studies of body mass index yield new insights
   for obesity biology. Nature 518:197–206.
   [DOI](https://doi.org/10.1038/nature14177);
   [author manuscript](https://www.pure.ed.ac.uk/ws/files/20145922/Genetic_studies_of_body_mass_index_yield_new_insights_for_obesity_biology.pdf).
2. [GIANT release and data dictionary](https://giant-consortium.web.broadinstitute.org/images/b/b9/Data_File_Description_2012-2015_GIANT_GWAS_Summary_Statistics.docx).
3. Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate.
   [DOI:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
