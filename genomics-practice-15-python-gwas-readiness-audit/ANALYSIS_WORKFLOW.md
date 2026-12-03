# Project 15 analysis workflow

Status: executed and validated on the explicitly bounded source subset.

## Scope and analysis plan

The primary analysis audits numerical integrity and downstream readiness of the
first 100,000 unchanged records from the GIANT 2015 European-ancestry BMI file.
It is a summary-statistics-only project. There are no individual phenotypes,
genotypes or newly fitted association models.

Rows were selected by original source position before audit rules were applied.
The complete source has 2,554,637 records. Neither subset enrichment nor
genome-wide representativeness is claimed.

## Data flow and provenance

retrieve_data.py -> full-source SHA-256 -> header and first 100,000 records ->
deterministic gzip -> subset SHA-256 -> schema and row audit -> metadata gate ->
sensitivity summaries -> plots and stakeholder report -> final workflow receipt.

The original download is not bundled; the smaller, genuine text subset is.
No numerical field was edited during extraction. The reconstructed gzip matched
the bundled subset byte-for-byte. Full source, subset and dictionary hashes and
the exact URLs appear in data/source_manifest.json.

The provider's current 2018-file correction notice is not silently applied to
the distinct 2015 file used here.

## Workflow automation and failure behaviour

run_pipeline.py computes a signature from the input subset, configuration,
source manifest, study metadata, requirements, analytical code and installed
software versions. --dry-run verifies source identity/schema and prints a plan
without creating the output directory.

A cached result is accepted only when its signature and every recorded output
hash match. Otherwise all analytical stages rerun. The old success receipt is
removed before a rerun, and a new receipt is written only after completion.
An interrupted run can leave partial files, but without a success receipt they
must not be accepted as a validated result.

This is a bounded Python workflow rather than an HPC association pipeline.
It executes locally with approximately 100,000 rows in memory; it is not
advertised as a full-scale streaming implementation.

## Source semantics and readiness

A1 is the effect allele according to the provider dictionary; A2 is the other
allele. The dictionary describes hg19 positive-strand context. This does not
replace explicit variant-reference matching: coordinates are absent and no
reference alignment is executed.

Freq1.Hapmap is A1 frequency from HapMap CEU. It is not study EAF. Missing
reference values are retained as missing; no study frequency is imputed.

N values are retained as positive numerical values, including fractional values.
The dictionary's generic description does not establish whether those values
are literal, effective or otherwise weighted observations. They are flagged
without rounding. No case/control effective-N calculation is performed.

The effect unit and exact genomic-control status remain unresolved. Filename
nogc and general dictionary correction language are recorded as a discrepancy
requiring clarification, not reconciled by assumption.

## Numerical validation

Required source columns are SNP, A1, A2, Freq1.Hapmap, b, se, p and N.

Fatal reasons include missing variant ID, invalid/equal single-base alleles,
nonfinite or invalid beta/SE/p/N, invalid supplied reference frequency, and
duplicate SNP/A1/A2 keys. All instances of a duplicate key are held rather
than selecting an arbitrary winner.

Review reasons include palindromic alleles, missing external reference
frequency, fractional N, N below the configured review threshold and an
unresolved Wald relation. Review flags do not replace or reject valid
association values.

The complete row ledger retains source_row so every audit result can be traced
to unchanged input text. Flags overlap and must not be summed to derive
distinct patient or variant counts.

## Precision-aware p-value diagnostic

The unadjusted two-sided Wald approximation uses z=beta/SE and
-log10(p)=-[log(2)+log(Phi(-abs(z)))]/log(10).
SciPy log-survival calculations avoid underflow for large z.

Source p is parsed with Decimal and must be in (0,1]. It is never replaced
by an arbitrary floor or recomputed Wald p. Tests include a 1e-400 numerical
stress fixture derived by explicitly mutating a genuine row.

For each displayed beta and SE, half of the final represented decimal unit
defines an interval. The resulting minimum and maximum absolute z values
define a Wald log-p interval. The source p's display interval is also allowed.
A review flag is raised when the intervals are separated by more than the
configured 0.1 log10 units. Thresholds 0.05, 0.1, 0.25 and 0.5 are reported.

These intervals are a sensitivity approximation, not proof of an upstream
rounding convention or equivalence after genomic control. A diagnostic mismatch
would require review, never automatic rewriting of the p-value.

## Coverage and allele sensitivity

N<200,000 is a dataset-specific attention threshold, not a universal GWAS QC
standard. Additional thresholds 100,000, 150,000 and 250,000 show the effect of
this choice. No rows are excluded solely by N coverage.

A/T and C/G pairs are flagged as palindromic. External CEU frequency is not used
to infer study orientation, including when its value is far from 0.5. Resolving
these sites requires a defensible reference and appropriate study information.

## Verified findings

All 100,000 rows passed the numerical rules; 25,920 had at least one review
flag. There were 15,631 palindromic pairs, 12,127 N-coverage review rows,
4,515 missing reference frequencies and 4,431 fractional N values.

Thirty-seven point-estimate comparisons exceeded 0.1 log10 units, but none
remained outside the display-precision intervals. Six metadata fields are
unresolved or missing. The result is an audit success and a downstream
harmonization hold, not evidence that the file is universally analysis-ready.

## Reproduction and operational checks

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 run_pipeline.py --dry-run
python3 run_pipeline.py
python3 -m unittest discover -s tests -v
python3 run_pipeline.py --output rerun_outputs
```

To reconstruct the subset from an existing full download:

```bash
python3 retrieve_data.py --full-source /path/to/SNP_gwas_mc_merge_nogc.tbl.uniq.gz --output data/rebuilt_subset.tsv.gz
```

Without --full-source, the retriever downloads the versioned source URL and
requires its exact pinned hash. Existing mismatched inputs are refused.

Analytical outputs have deterministic CSV formatting and gzip mtime=0.
A final receipt records hashes after successful completion. SVG/PNG rendering
can differ across platforms; numerical reproducibility is evaluated separately.

## Automated validation

Twenty-four tests cover source identity, schema, raw source values, row
alignment, reference-versus-study frequency, N preservation, palindromes,
nonfinite/zero/invalid inputs, extreme p-values, fractional N review,
display precision, sign invariance, non-destructive review flags, duplicate
rejection, ledger counts, metadata hold, output hashes, read-only planning and
verified resume.

Invalid-input mutations are explicitly labelled software-test fixtures and
are never used as analytical data.

## Scientific and engineering limits

This audit cannot establish reference-allele concordance, imputation quality,
effective sample counts, sample overlap, causal effects or African-population
transportability. No lambda-GC, Manhattan plot or representative QQ plot is
produced from the source-order subset. Significant rows are not independent
loci. Further analyses remain blocked until their required references and
assumptions are resolved.
