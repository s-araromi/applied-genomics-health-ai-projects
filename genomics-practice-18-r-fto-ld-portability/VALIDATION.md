# Project 18 validation record

Status: executed and validated on 14 December 2026.

## Source evidence

The official Phase 3 chromosome 16 v5a VCF, tabix index and population panel
were retrieved from the AWS mirror linked by IGSR. The complete chromosome
VCF was downloaded and SHA-256 hashed. Ten original named rows from a
2,202-variant window were retained with the original header and all 2,504 samples.
Independent extraction from the local pinned complete source reproduced both
bundled subset and panel SHA-256 values.

All ten live RefSNP API records were checked. Each returned the expected ID
and active primary_snapshot_data without merged or withdrawn snapshot data.
Compact dated status receipts and direct URLs are included. No GRCh38
coordinates were substituted for GRCh37 source positions.

## Executed checks

R 4.6.0 in webR 0.6.1 executed the complete workflow with base packages and tools.
Python 3.12.14 independently reconstructed four-haplotype counts and all
1,440 pair/group LD statistics using its standard library. Pysam 0.23.3
performed source extraction.

Twenty automated R analytical checks passed. Seven workflow integration checks
passed, including read-only behavior, cache verification, corruption refusal,
forced numerical regeneration, invalid configuration and changed-source refusal.
The seeded forced rerun reproduced numerical CSV hashes in the same runtime.

All 45 bootstrap intervals had 500 finite replicates. All nine pooled-D
decompositions matched within 1e-12. Source pins, workflow receipts and
independent numerical checks passed. The final SVG was rendered and inspected
for marker order, common color scaling, labels, boundaries and interval values.

## Interpretation and unverified work

The rs9939609/rs1421085 r-squared estimates were 0.9177 in EUR and 0.0544
in AFR, with the other groups reported explicitly. No association effect,
individual risk or causal interpretation was inferred.

External-reference replication, phenotype association,
fine-mapping, clinical validation and uncertainty from genotyping/phase errors
remain unperformed. The bootstrap assumes independent sampled individuals;
the source panel alone does not prove absence of cryptic relatedness.

## Subsequent native macOS validation

Native execution passed 20 analytical checks and seven workflow integration
checks. Independent Python verification passed for all 1,440 pair/group
estimates, haplotype counts, mixture identities and receipt hashes.

The 45 hands-on r-squared estimates matched the verified reference within
1e-12; the observed maximum absolute difference was 9.992007e-16.
Sample counts, interval bounds, threshold flags and group summaries passed
the checks in verify_learning_outputs.R.
