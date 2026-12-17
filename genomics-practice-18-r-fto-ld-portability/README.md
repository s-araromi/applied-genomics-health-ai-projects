# Project 18: Population-specific LD at the FTO region

## Project overview

This R project assessed whether nine selected FTO-region markers tagged the
same reference variant consistently across 1000 Genomes populations. It
combined phased-haplotype validation, population-stratified linkage
disequilibrium (LD), paired-individual uncertainty estimation and an exact
decomposition of pooled LD. A tested offline workflow produced complete
numerical outputs, a figure and a stakeholder report.

The analysis extended the portfolio's BMI summary-statistic work to reference
LD interpretation. It did not estimate BMI associations or individual risk.

## Analytical question

How consistently did the selected markers tag rs9939609 across the released
population groups, and how did pooled LD combine within-group co-inheritance
with differences in allele frequencies between groups?

## Biological or clinical context

LD describes non-independent inheritance of alleles at different markers.
A marker associated with a phenotype may tag another variant through LD;
the reference correlation can differ across sampled populations. This makes
LD relevant to interpretation of GWAS results, while neither LD nor its
population variation establishes a causal mechanism or an effect on BMI.

## Data source

The source was the **1000 Genomes Phase 3 integrated v5a, 20130502 release**,
on **GRCh37**, with all **2,504 samples**.

- [Official IGSR Phase 3 collection](https://www.internationalgenome.org/data-portal/data-collection/phase3)
- [Official AWS mirror record](https://registry.opendata.aws/1000-genomes/)
- [Exact chromosome 16 VCF](https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr16.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz)
- [Exact tabix index](https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr16.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz.tbi)
- [Sample population panel](https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel)

Ten prespecified SNVs within GRCh37 chr16:53,780,000–53,860,000 were retained
as original VCF text rows with the original header. The window contained
2,202 source variants; this was an explicitly selected ten-marker panel,
not an exhaustive regional analysis.

| Marker / current record | GRCh37 position | REF | ALT |
| --- | ---: | --- | --- |
| [rs1421085](https://www.ncbi.nlm.nih.gov/snp/rs1421085) | 53800954 | T | C |
| [rs1558902](https://www.ncbi.nlm.nih.gov/snp/rs1558902) | 53803574 | T | A |
| [rs1121980](https://www.ncbi.nlm.nih.gov/snp/rs1121980) | 53809247 | G | A |
| [rs17817449](https://www.ncbi.nlm.nih.gov/snp/rs17817449) | 53813367 | T | G |
| [rs8050136](https://www.ncbi.nlm.nih.gov/snp/rs8050136) | 53816275 | C | A |
| [rs3751812](https://www.ncbi.nlm.nih.gov/snp/rs3751812) | 53818460 | G | T |
| [rs9939609](https://www.ncbi.nlm.nih.gov/snp/rs9939609) | 53820527 | T | A |
| [rs7202116](https://www.ncbi.nlm.nih.gov/snp/rs7202116) | 53821615 | A | G |
| [rs9941349](https://www.ncbi.nlm.nih.gov/snp/rs9941349) | 53825488 | C | T |
| [rs9930506](https://www.ncbi.nlm.nih.gov/snp/rs9930506) | 53830465 | A | G |

REF/ALT are source coding labels, not designated risk or protective alleles.
Exact source and subset hashes are in data/provenance.json.

## Reference or data-quality assessment

The release, panel and ten current RefSNP records were checked on
**14 December 2026**. All ten returned active primary RefSNP snapshots,
without a merged or withdrawn snapshot. Compact status receipts and direct
API URLs are supplied in data/rs*.json. Current record validation did not
replace historical GRCh37 coordinates with current-build positions.

All ten source records were PASS, biallelic SNVs with phased diploid GT calls.
All 25,040 sample/marker genotypes were complete. Sample identifiers matched
the panel exactly. There were 26 source populations within five source
super-population labels: AFR 661, AMR 347, EAS 504, EUR 503 and SAS 489.
These labels summarize this reference collection, not discrete biological
categories or individual ancestry diagnoses.

## Data usage

The 1000 Genomes data are available without embargo, subject to appropriate
citation and applicable source terms. No Creative Commons license was invented.
[DATA_USAGE.md](DATA_USAGE.md) records provider links and qualifications.
Only public reference genotypes were used; no individual reidentification,
clinical linkage or phenotype inference was attempted.

## Methods

The workflow validated source integrity, assembly context, variant qualification,
phase and sample mapping. It computed two-locus haplotype frequencies, signed
D, signed D-prime and r-squared for all 45 marker pairs in each of 26 populations,
five super-populations and pooled data: **1,440 pair/group estimates**.

For the nine anchor pairs in five super-populations, 500 empirical bootstrap
resamples retained both phased chromosomes of each sampled person. Percentile
intervals and a prespecified r-squared threshold of 0.8 were reported.
Pooled D was decomposed exactly into weighted within-group D and the weighted
between-group covariance of ALT frequencies.

## Results

For rs9939609 versus rs1421085:

| Source label | Individuals | r-squared | Paired-person 95% interval | Signed D-prime |
| --- | ---: | ---: | --- | ---: |
| AFR | 661 | 0.0544 | 0.0405–0.0715 | 0.9466 |
| AMR | 347 | 0.7592 | 0.6834–0.8285 | 0.9265 |
| EAS | 504 | 0.9580 | 0.9204–0.9868 | 0.9788 |
| EUR | 503 | 0.9177 | 0.8851–0.9513 | 0.9958 |
| SAS | 489 | 0.9157 | 0.8766–0.9467 | 1.0000 |

High D-prime alongside low r-squared in AFR illustrates that these statistics
answer different questions: high normalized disequilibrium does not guarantee
high allele-prediction correlation when allele frequencies differ.

| Source label | Candidates with point r-squared >=0.8 | Candidates with lower interval bound >=0.8 |
| --- | ---: | ---: |
| AFR | 1 | 1 |
| AMR | 4 | 3 |
| EAS | 6 | 6 |
| EUR | 9 | 9 |
| SAS | 6 | 6 |

Counts refer only to the nine selected candidates relative to rs9939609.
They are not genome-wide tag counts or a clinical marker recommendation.
All 45 anchor/group intervals had 500 finite bootstrap estimates.
The nine mixture decompositions matched pooled D within 1e-12.

![Population-specific haplotype LD and anchor-pair uncertainty](outputs/analysis.svg)

Heatmaps use a common 0–1 scale: pale colors indicate low r-squared and darker
red indicates high r-squared.

## Interpretation

A selected marker panel that tightly tagged rs9939609 in EUR did not retain
the same reference correlations in every group. A universal tagging assumption
was therefore unsupported for this panel. This does not establish that a BMI
effect differs, that any variant is causal, or that a person's ancestry or
disease risk can be inferred.

The pooled-D decomposition showed why pooled reference LD must be interpreted
with its group composition. Between-group allele-frequency differences can
increase or decrease pooled D. Population-level results remain available to
avoid treating a broad super-population label as homogeneous.

## Output files

All files are under outputs/.

| File | Content |
| --- | --- |
| variant_qc.csv | Exact source markers, alleles, positions, ALT counts and missingness |
| sample_counts.csv | Sample counts by source population and super-population |
| pairwise_ld.csv | 1,440 pair/group estimates and four haplotype counts |
| anchor_intervals.csv | 45 anchor/group intervals and descriptive tagging flags |
| mixture_decomposition.csv | Nine exact pooled-D decompositions |
| tag_summary.csv | Candidate counts at the declared threshold |
| analysis.svg | Five LD matrices and one uncertainty panel |
| STAKEHOLDER_REPORT.md | Findings, interpretation limits and decision |
| sessionInfo.txt / receipt.csv | Executed environment and workflow-integrity receipt |

## Hands-on analysis in RStudio

I completed a guided analysis in [01_explore_data.R](01_explore_data.R),
covering sample alignment, allele frequencies, haplotype counts, LD,
person-level bootstrap intervals and pooled-D decomposition.

My analysis includes 45 anchor/group comparisons. Its figures, numerical
results and [analysis report](learning_outputs/analysis_report.md) are in
learning_outputs/. The full reference workflow additionally analyses all
marker pairs across the population groups.

From this project directory, reproduce my analysis and verify its outputs:

    Rscript --vanilla -e 'pdf(file = NULL); source("01_explore_data.R"); dev.off()'
    Rscript --vanilla verify_learning_outputs.R

All 45 hands-on r-squared estimates matched the independently verified
reference within 1e-12. Bootstrap endpoints use different random seeds;
interval bounds, threshold flags and group summaries are checked separately.

## Reproducibility

Requires R >=4.3 with base/recommended packages and Python >=3.10 standard
library for independent verification. Offline analysis needs no package
installation or network access.

```bash
cd genomics-practice-18-r-fto-ld-portability
Rscript run_pipeline.R --dry-run
Rscript run_pipeline.R --force
Rscript tests/test_analysis.R
Rscript tests/test_workflow.R
python3 verify_results.py
Rscript run_pipeline.R
```

The workflow was originally validated using **R 4.6.0 in webR**, with
independent Python verification. Native R/macOS analytical, workflow and
independent numerical checks have subsequently passed. The executed
environment is recorded in outputs/sessionInfo.txt.
The final ordinary run verifies hashes before reusing results; use --force
to execute on a new computer.

Optional authentic subset reconstruction uses Python 3.12 and pysam 0.23.3:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-retrieval.txt
python retrieve_data.py
# Optional current RefSNP status check; historical source data are unchanged:
python verify_records.py
```

The retrieval code uses the official AWS mirror's indexed VCF access, or accepts
a local complete VCF/index/panel with --source-dir. Changed subset or panel
hashes stop replacement. See [ANALYSIS_WORKFLOW.md](ANALYSIS_WORKFLOW.md).

## Technical competencies demonstrated

- Source-pinned, bounded retrieval of phased genomic records.
- VCF validation, reference assembly handling and exact metadata joins.
- Haplotype-based LD, group stratification and sampling uncertainty.
- Paired-individual resampling and algebraic mixture decomposition.
- Independent numerical verification, workflow automation and integrity testing.
- Reference-data ethics and stakeholder communication.

## Limitations

The panel was selected, small and local. The historical low-coverage release
has genotype and phasing uncertainty that empirical resampling does not model.
Bootstrap intervals condition on this release and group membership, assume
independent sampled people and are not simultaneous intervals over all pairs.
The source panel alone does not establish absence of cryptic relatedness.
Small population-level groups produce less precise LD estimates, and estimates
are not corrected for finite-sample bias.

No BMI phenotype, association summary statistics, causal fine-mapping, effect
harmonization, score performance or external validation was analyzed.
The r-squared threshold is descriptive and does not validate imputation quality.
GRCh37 coordinates must not be silently mixed with GRCh38.

## References

1. 1000 Genomes Project Consortium (2015). A global reference for human genetic
   variation. Nature 526:68–74. [DOI](https://doi.org/10.1038/nature15393).
2. [IGSR data access and citation](https://www.internationalgenome.org/data/).
3. [IGSR terms and reuse statement](https://www.internationalgenome.org/IGSR_disclaimer/).
4. [Official AWS mirror and reuse information](https://registry.opendata.aws/1000-genomes/).
5. [NCBI RefSNP JSON documentation](https://github.com/ncbi/dbsnp/blob/master/tutorials/Json_tutorial.txt).
