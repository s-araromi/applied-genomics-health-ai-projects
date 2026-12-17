# Applied Genomics and Health AI Projects

My progressive, reproducible portfolio of practical genomics, bioinformatics,
healthcare data analysis, and artificial intelligence projects using genuine,
publicly accessible datasets.

## Portfolio objective

Build skills in biological data acquisition, quality control, reproducible
programming, statistical analysis, visualization, and scientifically responsible
interpretation.

Every project identifies its original data source, states relevant reuse terms,
and documents how its findings were produced. No invented or simulated datasets
are substituted for genuine source data.

## Project development

Projects are organized chronologically and increase in analytical and technical
scope. Initial projects focus on biological data retrieval, sequence analysis,
data cleaning, quality assessment, and visualization. Subsequent projects extend
into genomic annotation, gene expression, statistical modelling, RNA sequencing,
genome-wide association studies, machine learning, model evaluation, workflow
automation, and healthcare AI.

Each project documents its analytical question, public dataset, methodology,
reproducible code, results, interpretation, and limitations.

## Projects

| No. | Project | Language | Public data source | Methods and technical skills |
| --- | --- | --- | --- | --- |
| 01 | [GC-content analysis of cardiovascular and folate-pathway transcripts](genomics-practice-01-python-gc-content-refseq/) | Python | NCBI RefSeq: MTHFR, ACE, AGT, and NOS3 | API access, FASTA parsing, sequence quality control, nucleotide counting, CSV reporting, and scientific interpretation |
| 02 | [Comparative genomic annotation and gene-transcript structure analysis](genomics-practice-02-r-gene-annotation-analysis/) | R | NCBI Gene: MTHFR, ACE, AGT, and NOS3 | Gene coordinates, strand orientation, exon summaries, reference-assembly handling, and cross-project integration |
| 03 | [Paired-end FASTQ read quality control](genomics-practice-03-python-fastq-read-quality-control/) | Python | ENA run ERR194147, NA12878 whole-genome sequencing | Streaming FASTQ subsets, paired-read validation, Phred scores, per-cycle quality, checksums, and QC visualization |
| 04 | [Paired GEO expression-matrix quality assessment](genomics-practice-04-r-geo-expression-quality-control/) | R | NCBI GEO GSE19804 and GPL570 | Expression-matrix parsing, paired-sample validation, distributional QC, correlations, review flags, and reproducible graphics |
| 05 | [Paired lung-tissue differential-expression analysis](genomics-practice-05-python-paired-differential-expression/) | Python | NCBI GEO GSE19804 and GPL570 | Paired statistical testing, BH correction, effect-size criteria, annotation integration, sensitivity analysis, and gene-level reporting |
| 06 | [Functional enrichment of paired lung-tumor expression signals](genomics-practice-06-r-functional-enrichment/) | R | GSE19804-derived results, Gene Ontology, and Reactome | Platform-aware over-representation, ontology propagation, evidence sensitivity, FDR control, redundancy reduction, and pathway reporting |
| 07 | [CFTR ClinVar classification-conflict audit](genomics-practice-07-python-clinvar-conflict-audit/) | Python | NCBI ClinVar, 2026-09-28 snapshot | E-utilities retrieval, JSON/XML parsing, versioned-record validation, conflict decomposition, evidence triage, and reproducible reporting |
| 08 | [Population genotype structure audit](genomics-practice-08-r-population-genotype-structure/) | R | 1000 Genomes Phase 3 integrated v5a, rs4988235 and all 2,504 samples | Genotype validation, stratified exact HWE tests, BH correction, carrier intervals, frequency-mixture decomposition, and reproducible reporting |
| 09 | [Cross-cohort lung-tumor expression replication](genomics-practice-09-python-cross-cohort-expression-replication/) | Python | NCBI GEO GSE19804/GPL570 and GSE10072/GPL96 | Cross-platform gene mapping, paired discovery and validation, cluster-robust sensitivity analysis, effect synthesis, heterogeneity assessment, and automated testing |
| 10 | [Paired RNA-seq glucocorticoid response analysis](genomics-practice-10-r-paired-rnaseq-response/) | R | NCBI GEO GSE52778; Bioconductor airway 1.32.0 | Donor-adjusted negative-binomial modelling, effect-threshold tests, FDR control, VST/PCA, design sensitivity, and donor-omission refits |
| 11 | [Nested-validated breast-tumor relapse classification](genomics-practice-11-python-nested-relapse-classification/) | Python | NCBI GEO GSE2034 and GPL96 | Five-year endpoint construction, nested cross-validation, regularized classification, calibration, comparator models, bootstrap intervals, and feature stability |
| 12 | [Patient-independent arrhythmia classification](genomics-practice-12-r-patient-independent-arrhythmia-classification/) | R | PhysioNet MIT-BIH Arrhythmia Database 1.0.0 | WFDB parsing, ECG feature engineering, record-grouped validation, interpretable classification, calibration, ablation, and clustered bootstrap intervals |
| 13 | [Single-cell PBMC cluster stability](genomics-practice-13-python-single-cell-cluster-stability/) | Python | 10x Genomics PBMC3k, Cell Ranger 1.1.0 | Sparse counts, barcode QC, variable genes, PCA, clustering sensitivity, marker summaries, and subsample stability |
| 14 | [Censoring-aware heart-failure survival analysis](genomics-practice-14-r-heart-failure-survival/) | R | UCI Heart Failure Clinical Records, dataset 519 | Cox modelling, right censoring, IPCW scoring, repeated validation, conditional bootstrap comparisons, calibration and PH diagnostics |
| 15 | [GWAS summary-statistic readiness audit](genomics-practice-15-python-gwas-readiness-audit/) | Python | GIANT 2015 BMI European-ancestry summary statistics; disclosed 100,000-row subset | Precision-aware numerical validation, allele/metadata review, source hashing, configurable thresholds, resumable workflow, integrity receipts and stakeholder reporting |
| 16 | [Sex-stratified BMI effect heterogeneity](genomics-practice-16-r-bmi-effect-heterogeneity/) | R | GIANT 2015 BMI Men Only and Women Only; disclosed matched subset | Allele harmonization, effect contrasts, BH adjustment, covariance and precision sensitivity, descriptive synthesis, integrity receipts, independent verification and stakeholder reporting |
| 17 | [Kidney-disease classification and missingness audit](genomics-practice-17-python-ckd-missingness-audit/) | Python | UCI Chronic Kidney Disease, dataset 336; all 400 released records | Group-aware nested validation, calibrated classification, missingness-only comparator, diagnostic-proxy ablation, subgroup assessment, held-out importance, conditional intervals and integrity receipts |
| 18 | [Population-specific LD at the FTO region](genomics-practice-18-r-fto-ld-portability/) | R | 1000 Genomes Phase 3 integrated v5a, GRCh37; ten named SNVs and all 2,504 samples | Phased VCF validation, stratified haplotype LD, paired-person intervals, tagging sensitivity, pooled-D decomposition, independent verification and integrity receipts |

## Repository organization

Each project is stored in its own numbered folder:

```text
genomics-practice-NN-language-short-kebab-case-topic/
```

Each project contains the analysis code, dataset documentation, reproduction
instructions, results, and relevant output files.

## Getting started

Project 18 uses R >=4.3 with base/recommended packages and Python >=3.10
standard library for independent verification. The bundled genuine reference
subset supports offline analysis.

```bash
cd genomics-practice-18-r-fto-ld-portability
Rscript run_pipeline.R --dry-run
Rscript run_pipeline.R --force
Rscript tests/test_analysis.R
Rscript tests/test_workflow.R
python3 verify_results.py
```

## Data ethics and reproducibility

- Use publicly available reference records instead of identifiable patient data.
- Link directly to the authoritative source for every dataset.
- Use versioned accession numbers where available to support reproducibility.
- Check whether reference records are reviewed, current, or suppressed.
- Distinguish exploratory findings from validated clinical conclusions.
- Follow each data provider’s access, attribution, and reuse requirements.
