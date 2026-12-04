# Project 16 analysis workflow

## Analysis status and scope

Executed: pinned source retrieval, subset extraction, offline R analysis,
automated analytical tests, Python retrieval tests, independent numerical
verification, cached-output verification and controlled regeneration.

Validated: every reported contrast, BH values, conservative rounding
p-values, covariance scenario counts, input/output receipt and source
reconstruction. Native desktop R and import into the user's GitHub checkout
remain unverified. No commit or push was performed.

The analysis plan was configured before numerical inspection. The primary
family was all eligible variants. Sensitivity families were kept separate.

## Data flow and provenance

retrieve_data.py checks complete-source SHA-256 values, reads each genuine
compressed file sequentially, retains the first 100,000 men's data rows, and
scans the complete women's file for all selected IDs. It writes original header
and row bytes with deterministic gzip metadata. No p-value filtering or
fabrication occurs. Temporary retrieval files are discarded after verification.

data/source_manifest.json records the 2015 release, direct record URLs,
verification date, exact source/subset hashes, full row counts and full-source
maximum N. data/integrity.csv provides base-R MD5 input checks; SHA-256 is the
authoritative source pin used by the independent Python verifier/retriever.

Full-source maxima were 152,893 for men and 171,977 for women. They were obtained
by scanning all rows, not by estimating sample sizes from the selected subset.
The provider dictionary SHA-256 was
82dd62cc6bf5abdd1fb069794d11e674a314c2de28380df568fb70961fc3d607.

The provider page and both exact releases remained accessible on 30 November
2026 without an observed withdrawal/suppression notice. This verifies release
availability, not a current dbSNP-status review of all historical rsIDs.
The publication's Methods (Phenotype, Study design, and Meta-analysis) establish
the transformed scale, sex-stratified analyses and family contributions.

## Validation and exclusion rules

R reads every source field as character text first, preserving displayed
precision. Numeric validity requires finite b, finite positive SE and N,
and p in [0,1]. Fractional N is retained. Missing reference frequency alone does
not exclude a row because that frequency is not used for alignment.

The audit ledger assigns one status per selected men row in this priority:

1. Duplicate men ID or matched duplicate women ID.
2. No matching women row.
3. Invalid or identical non-SNV alleles.
4. Invalid b, SE, p or N in either stratum.
5. Palindromic A/T or C/G allele pair.
6. Allele mismatch.
7. Eligible swapped pair, or eligible exact pair.

The assignment code applies lower-priority rules first and overwrites with
higher-priority rules. Both duplicate directions are excluded, rather than
choosing an arbitrary representative. The join uses rsID, never row position.
Women alleles in reversed order require multiplying beta by -1. Exact pairs
require +1. Complements and unresolved pairs are not rescued.

Observed accounting: 63 missing matches, 15,593 palindromes, 84,344 eligible
exact pairs; zero rows in the other categories. The actual code retains all
categories as handling rules even when unobserved in this subset.

## Primary contrast

Let b_m and b_w be effects for the same allele, with standard errors s_m and
s_w. The difference is d=b_m-b_w and

```text
variance(d | rho) = s_m² + s_w² - 2*rho*s_m*s_w
z = d / sqrt(variance)
p_difference = 2*Phi(-abs(z))
95% interval = d ± 1.959964*sqrt(variance)
```

Primary rho=0 is an independence approximation for errors in the two strata.
The labels alone do not prove independence: related participants across strata
and shared study procedures may induce covariance. The scenario values
-0.10 and +0.10 were assumptions, not estimates or an established plausible
range. Covariance is expressed between estimation errors, not between the
genetic effects across SNPs; the observed cross-SNP beta correlation is not
an appropriate substitute.

The provider's original p-values were retained as separate fields because
release rounding and genomic-control processing can prevent exact agreement
with b/SE-derived values. The filename's nogc token does not resolve the
general dictionary's genomic-control description. No claim was made that the
new contrast reproduces a provider interaction statistic.

BH adjustment used the complete eligible family, including all nonsignificant
rows. Nominal p<0.05 counts are descriptive. Genetic linkage creates dependence;
BH's usual FDR guarantee is conditional on its dependence assumptions. These
subset q-values are not full-genome error control.

## Descriptive synthesis

With weights w_m=1/s_m² and w_w=1/s_w², pooled beta is
(w_m*b_m+w_w*b_w)/(w_m+w_w), and pooled SE is sqrt(1/(w_m+w_w)).
Q is the sum of weighted squared deviations from pooled beta.
For two strata and rho=0, Q=z²; the workflow tests this identity for every row.
I-squared is max(0,(Q-1)/Q), with zero when Q=0. With only two estimates,
I-squared is imprecise and is reported as a descriptive diagnostic.
Pooling is not a new independent study and is not tested as a primary endpoint.

## Precision and coverage sensitivity

A numeric source string's last displayed decimal place determines a half-unit
interval under a rounding-to-nearest assumption. For example, a displayed
0.004 contributes ±0.0005. Scientific notation is handled explicitly.
A displayed integer zero has a deliberately wide ±0.5 interval under this
literal rule. These bounds are conservative descriptions of printing precision,
not confidence intervals for the true underlying parameter.

The least extreme absolute difference is
max(0,abs(d)-halfunit(b_m)-halfunit(b_w)).
The largest denominator at rho=0 is
sqrt((s_m+halfunit(s_m))²+(s_w+halfunit(s_w))²).
Their ratio yields the least extreme z and largest p. The opposite endpoints
give the smallest p. All SE lower endpoints must remain positive.
BH is recomputed on the vector of largest p-values in the same family.
The result is a conservative rounding sensitivity under these assumptions;
it does not model covariance and rounding jointly.

High coverage required N_m/152893>=0.80 and N_w/171977>=0.80.
This retained 2,829 variants. BH was recomputed within that smaller family
for each rho. N coverage is a release-relative criterion, not proof of
imputation quality, sample independence, or homogeneous ancestry.

## Executed results and interpretation

The 84,344 primary contrasts included 2,329 nominal p<0.05 results and
zero BH q<0.05 results. The smallest p was 5.9354583258e-5 at rs1033552,
with q≈0.99967. Conservative displayed-rounding bounds also produced zero
BH signals.

Full-family nominal counts at rho=-0.10, 0, +0.10 were 1,793, 2,329, 3,046;
every full-family BH count was zero. High-coverage-family BH counts were
0, 0, 2. rs10173073 and rs1033552 crossed the latter threshold only at
rho=+0.10 (q≈0.03969). Searching across scenarios was not multiplicity-adjusted.
They are conditional sensitivity findings, not validated interactions.

The figures show effect density, a contrast Q-Q plot, ordinary intervals for
the twelve smallest nominal p-values, and nominal-count covariance sensitivity.
The intervals are unadjusted and selected for display. Q-Q points need not be
independent. No genomic coordinate or independent-locus interpretation is implied.

## Workflow execution and integrity

Requires R>=4.3 with base/recommended packages; Python>=3.10 standard library.
Set the working directory to the project folder. Run:

```bash
python3 retrieve_data.py --verify
Rscript run_pipeline.R --dry-run
Rscript run_pipeline.R --force
Rscript tests/test_analysis.R
Rscript tests/test_workflow.R
python3 -m unittest discover -s tests -v
python3 verify_results.py
Rscript run_pipeline.R
```

--dry-run validates inputs/configuration and prints a plan without writes.
An ordinary run accepts only an empty output directory or a fully matching
receipt. --force explicitly regenerates declared outputs after inspection.
Changing code, input bytes, provenance or configuration invalidates the receipt.
Outputs are staged, numerical invariants are checked, and the receipt is written
last. Interrupted publication leaves no valid receipt and is refused on resume.
Unrelated files in outputs are not covered by the declared-output receipt.
MD5 detects accidental changes; it is not a security signature.

config.R defines alpha, N-coverage fraction, rho scenarios, rounding rho fixed
at zero, and number of displayed variants. Scenario families are exploratory.
sessionInfo.txt records the environment that produced the supplied outputs.
A cache hit checks bytes; it does not claim execution in the new runtime.
Use --force to execute on a new computer. Numerical CSV values should agree
within floating-point precision; SVG and sessionInfo bytes can vary by renderer.

Optional full-source reconstruction:

```bash
python3 retrieve_data.py
# Or, with previously downloaded complete sources named men.gz and women.gz:
python3 retrieve_data.py --source-dir /absolute/path/to/full-source-files
```

Downloads are staged. Both full-source and reconstructed-subset hashes must
match the manifest before existing bundled files are replaced. Failure stops
the workflow without silently changing the dataset.

## Automated verification

R tests operate on genuine GIANT rows. Allele reversal checks create an
equivalent representation of those same observations, not invented data.
Tests cover exact/swapped alignment, reordered joins, missing/duplicate IDs,
invalid SE rejection, real palindromes, Q=z², contrast symmetry, precision bounds,
BH monotonicity, correlation handling and unequal-vector rejection.

Python tests cover bundled hashes, authentic schema, join membership, streaming
hashing and rejection of a subset presented as a complete pinned source.
verify_results.py independently recomputes every primary contrast, BH q-value,
conservative rounding p-value and rho-scenario count using math.erfc and its own
BH implementation. It checks source bytes, result coverage and receipt hashes.

## Limitations and follow-up

A full-release study would require current variant mapping, an appropriate LD
reference, detailed cohort/trait harmonization and covariance assessment,
formal control across the prespecified inferential families, and independent
replication. No such follow-up was performed here. Findings cannot support
causal, clinical, ancestry-wide or individual-level conclusions.
