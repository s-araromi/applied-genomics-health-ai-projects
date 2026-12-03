# Project 15: GWAS Summary-Statistic Readiness Audit

Status: executed and validated on the disclosed GIANT BMI subset.

## Project overview

This project implemented an automated, reproducible audit of published GWAS
summary statistics. It preserved original effect estimates and source semantics
while distinguishing numerical failures, review flags and missing downstream
requirements. The workflow includes a read-only execution plan, content-based
resume checks, output hashes, sensitivity analyses and a stakeholder report.

## Analytical question

Which numerical and metadata properties of a public BMI association file permit
inspection, and which prevent confident cross-study harmonization without
additional references or clarification?

## Biological context

BMI is an anthropometric trait relevant to cardiometabolic research. Published
variant associations can inform research, but downstream uses require correct
effect-allele orientation, reference assembly, effect units and sample-size
semantics. This project assessed those prerequisites rather than estimating new
genetic effects or constructing a clinical score.

## Data source

- Provider: [GIANT consortium data release](https://giant-consortium.web.broadinstitute.org/index.php/GIANT_consortium_data_files#GWAS_Anthropometric_2015_BMI).
- Study: Locke et al. (2015), [DOI 10.1038/nature14177](https://doi.org/10.1038/nature14177),
  PMID 25673413.
- Exact release: 2015 BMI **European-ancestry** download,
  `SNP_gwas_mc_merge_nogc.tbl.uniq.gz`.
- [Direct source file](https://giant-consortium.web.broadinstitute.org/images/1/15/SNP_gwas_mc_merge_nogc.tbl.uniq.gz).
- [Provider's 2012–2015 data dictionary](https://giant-consortium.web.broadinstitute.org/images/b/b9/Data_File_Description_2012-2015_GIANT_GWAS_Summary_Statistics.docx).
- Complete downloaded source: 2,554,637 records, 35,869,809 compressed bytes.
- Audited subset: the header and first **100,000 unchanged source-order rows**.
  Selection did not depend on effect size, p-value or audit result.

The full source and bundled subset are SHA-256 pinned in
`data/source_manifest.json`. Reconstruction code retrieves and verifies the
complete source before reproducing the exact subset. The subset is an
engineering validation scope and is not a representative genome scan.

## Reference or data-quality assessment

The provider page, file and dictionary were accessible on **23 November 2026**.
No withdrawal or suppression notice for this 2015 file was observed. The
provider labels the download European ancestry, and its dictionary defines
first-allele effects and hg19 positive-strand allele context.

The dictionary and file expose important limitations:

- `Freq1.Hapmap` is external HapMap CEU frequency, not study effect-allele frequency.
- Chromosome, position and imputation quality are absent.
- The dictionary labels N as observations, but 4,431 audited rows contain
  fractional values; these are retained without conversion to literal counts.
- The general dictionary describes genomic-control-adjusted p-values, while
  the filename contains `nogc`; exact correction correspondence is unresolved.
- The exact phenotype-transformed unit of beta is not established by the
  downloaded dictionary.

The tool records these limits rather than filling missing fields by inference.

## Data usage

The GIANT provider explicitly releases summary data for examination of variant
and locus associations and requests citation of the original study. No
standardized Creative Commons license is asserted here. Reusers should retain
the provider attribution, release link, study citation and stated purpose.
See `DATA_USAGE.md`.

Only public aggregate statistics are included. No individual genotypes or
linked clinical records are used, and no participant-level QC is claimed.

## Methods

The audit checks schema, original-file identity, nonempty IDs, distinct
single-base alleles, finite signed effects, positive SE and N, valid p-values,
reference-frequency ranges and duplicate allele keys. Missing external
reference frequency is a review flag rather than a numerical association failure.
Fractional N is preserved and flagged for semantic review.

Palindromic A/T and C/G allele pairs are flagged because complementing the
strand can leave the allele letters unchanged. Source hg19 orientation is
documented, but no external reference alignment has been performed.

A diagnostic compares source -log10(p) with the unadjusted Wald approximation
from beta/SE. An interval sensitivity calculation allows half of the last
displayed digit for beta, SE and p. This addresses limited displayed precision;
it does not prove an exact rounding rule or resolve genomic-control ambiguity.
P-values as small as 1e-400 are handled with decimal arithmetic.

Review thresholds are configurable. The N<200,000 threshold is an inspection
threshold for this dataset, not a universal exclusion rule. Metadata readiness
is evaluated separately from numerical validity.

## Results

| Finding | Audited rows |
| --- | ---: |
| Numerically valid under the configured rules | 100,000 |
| Fatal numerical/allele-key failures | 0 |
| At least one review flag | 25,920 |
| Palindromic allele pairs | 15,631 |
| N below the 200,000 review threshold | 12,127 |
| Missing external reference frequency | 4,515 |
| Fractional source N values | 4,431 |

Flag counts overlap. Source N ranged from 50,068 to 322,150.

A simple point-estimate Wald comparison would flag 37 rows at a 0.1 log10-p
difference. None remained outside the displayed-precision intervals at the
configured tolerance. This supports avoiding automatic rejection based solely
on point-estimate discrepancies; it does not establish p-value equivalence
under every upstream correction.

Six metadata fields require further review or evidence. Cross-study
harmonization remains **blocked pending reference alignment and resolution of
required metadata**, including handling of palindromic alleles without study EAF.

The subset contains 48 rows with source p<5e-8. This is a count of correlated
source rows in a bounded subset, not a count of independent loci or new findings.

## Interpretation

All audited rows support numerical inspection, but numerical validity alone
does not establish readiness for downstream genetic analysis. The principal
risks are semantic: external frequency, uncertain N interpretation, missing
coordinates and quality fields, and unresolved statistical correspondence.

The audit provides a reproducible review queue and a justified hold decision
for automated harmonization. It does not claim a new biological discovery,
causal gene, transferable polygenic score or clinical benefit.

## Output files

- `outputs/variant_audit.csv.gz`: complete row-level audit and review ledger.
- `audit_summary.csv` and `audit_summary.json`: reconciled counts and scope.
- `flag_counts.csv`: nonexclusive reasons.
- `metadata_readiness.csv`: field-level evidence and unresolved requirements.
- `threshold_sensitivity.csv`: displayed-precision diagnostic thresholds.
- `coverage_sensitivity.csv`: N review thresholds.
- `source_top20_rows.tsv`: unchanged source values for the strongest 20 rows
  within the subset; no LD independence is implied.
- `gwas_audit.png` and `.svg`: audit diagnostics.
- `stakeholder_report.md`: decision and next requirements.
- `workflow_state.json`: input/environment signature and output hashes.

Paths without a prefix above are also inside `outputs/`.

## Reproducibility

Validated with Python 3.12.14 and the exact versions in `requirements.txt`.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 run_pipeline.py --dry-run
python3 run_pipeline.py
python3 -m unittest discover -s tests -v
```

The source subset is bundled for offline execution. Optional reconstruction:

```bash
python3 retrieve_data.py --output data/rebuilt_subset.tsv.gz
```

This downloads approximately 36 MB and verifies the full-source SHA-256.
A local full source can be supplied with --full-source. The default workflow
normally runs in under two minutes and checks cached output hashes before
resuming. Use --force to rerun or --output to use a separate result directory.

All 24 automated tests passed. Full subset reconstruction and a clean
analytical rerun were verified. Details are in `ANALYSIS_WORKFLOW.md`.

## Technical competencies demonstrated

Summary-statistic semantics; source and subset hashing; decimal-safe extreme
p-values; precision-aware statistical checks; configurable review rules;
duplicate handling; allele ambiguity; sample-size review; exclusion ledgers;
content-based workflow resumption; integrity receipts; automated tests;
sensitivity reporting and stakeholder communication.

## Limitations

Only the first 100,000 source-order rows were audited. Their genomic
distribution and significance proportions are not representative of the full
study. Source rsIDs were not mapped to positions or aligned to a FASTA.
No genotype QC, association fitting, LD pruning, inflation diagnosis,
fine-mapping, meta-analysis, PRS or Mendelian randomization was performed.

The rounding intervals are a sensitivity model. Historical file/dictionary
inconsistencies require upstream clarification. Reference frequencies cannot
substitute for study EAF, particularly for palindromic orientation or admixed
populations. A European-ancestry release cannot establish suitability for
African cohorts. This tool is an audit implementation, not the official
GWAS-SSF validator or a claim of standards compliance.

## References

1. Locke AE et al. Genetic studies of body mass index yield new insights for
   obesity biology. Nature. 2015;518:197–206. https://doi.org/10.1038/nature14177
2. GIANT consortium. 2015 BMI European-ancestry summary data and 2012–2015
   data dictionary. Provider links above; accessed 23 November 2026.
3. GWAS Catalog. Summary statistics documentation.
   https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/
