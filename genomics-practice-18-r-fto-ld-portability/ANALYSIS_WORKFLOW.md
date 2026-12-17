# Project 18 analysis workflow

## Scope and execution status

Executed and validated: official release retrieval, source hashing, bounded
VCF extraction, active RefSNP checks, phased-genotype/sample validation,
1,440 pair/group LD estimates, 45 anchor/group bootstrap intervals, nine pooled-D
decompositions, automated tests, independent Python checks and source
reconstruction.

The analysis plan and ten-marker panel were specified before inspecting LD
results. This was an exploratory reference-data analysis, not a registered
association study. Native R/macOS execution and clinical validation remain
unperformed.

## Source and data flow

Release: 1000 Genomes Phase 3 integrated v5a, dated 20130502, GRCh37.
The exact chromosome VCF, index and panel URLs and source hashes are recorded
in data/provenance.json. The original complete chromosome download was
495,134,005 bytes. Its SHA-256 was
59ce6190ce2f6796c3828bd2a37951a1bdb5a549226660f4ff4d81129f8f85bb.

The extraction window is 1-based inclusive chr16:53,780,000–53,860,000.
Pysam fetch uses zero-based half-open [53779999,53860000).
Only the ten named markers in retrieve_data.py were retained from 2,202
regional source rows. Neither frequency nor observed LD selected markers.
All samples and original selected VCF text rows/header were retained.
The subset and unchanged panel are pinned by SHA-256.

Data flow: source VCF/index/panel -> named-row subset -> base-R phase and
sample checks -> haplotype counts -> stratified LD -> paired-person bootstrap
and pooled-D audit -> CSV/SVG and stakeholder report -> output receipt.

The official AWS mirror was used for indexed access. EBI FTP was not queried
repeatedly by remote ranges. Reconstruction can also use a local complete
VCF/index/panel via --source-dir. Full-source SHA-256 identifies the initial
download; subset/panel SHA-256 checks govern reconstruction. Remote extraction
does not independently hash every unselected chromosome byte.

## Current record assessment

All ten live NCBI RefSNP API records returned matching refsnp_id and
primary_snapshot_data, with no merged_snapshot_data or withdrawn_snapshot_data
on 14 December 2026. Compact status receipts in data/rs*.json record the actual
check date, API URL and source record update date/build. verify_records.py
repeats this read-only live check and fails if status requires review.
No current-build coordinates were substituted into the GRCh37 VCF.

## Input validation

R/analysis.R reads the actual VCF header and sample columns. It requires ten
unique PASS, biallelic single-nucleotide records on chromosome 16 and GT-only
format. Genotypes must be phased diploid 0|0, 0|1, 1|0 or 1|1, with missing
allele notation parsed explicitly. The executed workflow then requires the
verified complete marker panel rather than silently excluding missing calls.

Sample names must match the entire 2,504-row panel exactly and uniquely.
Panel rows are reordered by a checked match, never assumed to follow VCF order.
Source labels must include AFR, AMR, EAS, EUR and SAS. All 25,040 observed
sample-marker genotypes passed completeness checks.

The parser returns two sample-by-marker binary matrices. The two entries
in a phased genotype remain paired to that person's first/second reference
haplotypes across the small region. These are computational phase estimates;
switch errors are not ruled out by the pipe character.

## Haplotype counts and LD

For each pair, four counts represent REF/REF, REF/ALT, ALT/REF and ALT/ALT.
Each person contributes two haplotypes. Pairwise-complete individual handling
is implemented at the counting level and tested, while the executed workflow
requires no missing genotypes.

Let pA and pB be ALT frequencies at the first/second marker, and pAB the
ALT/ALT haplotype frequency:

```text
D = pAB - pA*pB
r² = D² / (pA*(1-pA)*pB*(1-pB))
Dmax if D>=0: min(pA*(1-pB), (1-pA)*pB)
Dmax if D<0:  min(pA*pB, (1-pA)*(1-pB))
signed D-prime = D / Dmax
```

A monomorphic denominator yields NA rather than a fabricated zero.
Marker reversal preserves D and r-squared; reversing allele coding at one
marker reverses signed D and preserves r-squared. Tests verify these identities
on real genotypes and compare r-squared with direct haplotype correlation.

There are 45 unique pairs and 32 grouping contexts: 26 populations, five
super-populations and the pooled set, yielding 1,440 records. Groups follow
the published panel and are not inferred from genetic clustering.

## Paired-individual uncertainty and tagging

For nine pairs anchored at rs9939609 in each of five super-populations,
500 empirical bootstrap resamples were drawn with seed 20261214. Multinomial
resampling weights select released people with replacement. Matrix multiplication
of those weights by per-person four-haplotype-count vectors preserves both
chromosomes of each sampled person.

Percentile 2.5/97.5% limits summarize r-squared uncertainty under this sampling
scheme. All 45 intervals had 500 finite estimates. These intervals assume
independent sampled people, condition on this release, and exclude genotyping,
phase, label and broader population-representativeness uncertainty. They are
not simultaneous multiple-comparison intervals.

The prespecified 0.8 threshold is a descriptive tagging criterion, not a clinical
boundary or a guarantee about imputation. Both point-estimate and lower-bound
counts are reported. Neither marker selection nor thresholds were tuned using
the results. Counts describe only nine selected candidates.

## Exact pooled-D decomposition

For each anchor pair, let group weights equal pairwise-complete individuals
divided by the total number of complete individuals. Chromosome weights are
equivalent here because all individuals are diploid.

```text
D_pooled = sum(w_g * D_g) +
           [sum(w_g*pA_g*pB_g) - sum(w_g*pA_g)*sum(w_g*pB_g)]
```

The second term is the weighted between-group covariance of ALT frequencies.
It may have either sign. This identity holds for D; r-squared is nonlinear
and must not be averaged or decomposed by the same formula.
The calculation used the five super-populations and verified residuals below
1e-12 for all nine pairs.

For rs1421085, pooled D was 0.140502, within-group D was 0.143343 and the
between-frequency component was -0.002840. This is a decomposition of this
sample's reference composition, not a causal population comparison.

## Executed results and interpretation

For rs9939609/rs1421085, r-squared was AFR 0.05443, AMR 0.75923,
EAS 0.95800, EUR 0.91770 and SAS 0.91569. AFR signed D-prime was 0.94659,
showing why high D-prime need not imply strong predictive allele correlation.

The number of selected candidates with r-squared>=0.8 was AFR 1, AMR 4,
EAS 6, EUR 9 and SAS 6. Lower interval bound>=0.8 counts were 1,3,6,9,6.
A panel that tagged the anchor strongly in one reference group was therefore
not universal across these groups. No phenotype, BMI effect heterogeneity,
causality or individual health prediction was evaluated.

The figure uses common r-squared limits [0,1] across five matrices and shows
paired-person intervals for the rs1421085 anchor pair. All 26-population
results are exported to avoid replacing detailed group structure with only
broad labels.

## Reproduction and integrity

Requires base/recommended R >=4.3 and Python >=3.10 standard library for
verification. Run from the project directory:

```bash
Rscript run_pipeline.R --dry-run
Rscript run_pipeline.R --force
Rscript tests/test_analysis.R
Rscript tests/test_workflow.R
python3 verify_results.py
Rscript run_pipeline.R
```

The supplied results were executed with R 4.6.0 in webR 0.6.1.
A matching cached receipt verifies bytes; it does not establish execution in
a new native runtime. --force executes locally and replaces declared outputs.

Input MD5 checks detect accidental changes; authoritative subset/source SHA-256
pins are recorded separately and verified in Python. Code, configuration,
provenance and declared-output hashes form the R receipt. Bootstrap seed and
settings are in config.R. Native R may produce renderer/session metadata
differences; scientific CSV values should agree within numerical tolerance.

Writes are staged on the same filesystem. A valid receipt is removed before
publication and written only after all declared outputs have been replaced.
An interrupted publication therefore leaves an unverified output directory,
which is refused without --force. Only one writer should run at a time.
Unrelated extra output files are not covered by the declared-output receipt.

Optional reconstruction:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-retrieval.txt
python retrieve_data.py
# For a local cache named exactly as the original VCF/index/panel:
python retrieve_data.py --source-dir /absolute/path/to/source-cache
python verify_records.py
```

The retrieval code stages the small subset/panel beside the destination and
checks pinned bytes before replacement. It never substitutes another reference
release after a mismatch.

## Validation evidence and limitations

Twenty analytical checks covered real source dimensions, sample joins,
phase coding, group coverage, haplotype accounting, direct correlation,
marker/allele symmetry, invalid count rejection, monomorphism, bounds,
mixture identities and missing-call handling. Seven integration checks covered
read-only planning, initial run, verified resume, corrupted-output refusal,
forced numerical regeneration, invalid configuration and changed-source refusal.

The independent Python verifier reconstructed every four-haplotype count
directly from the actual VCF and panel and recomputed all 1,440 LD estimates.
It checked mixture identities, interval bounds, finite resample counts,
source pins and receipt hashes. It did not reimplement the R bootstrap random
number generator; its interval checks concern validity, while R integration
tested exact seeded numerical regeneration.

The panel is selected and local; finite-sample LD bias is uncorrected.
Reference labels, cryptic relatedness, phasing errors and limited population
sizes constrain interpretation. No phenotype association, fine-mapping,
effect harmonization, polygenic scoring, genetic diagnosis or clinical use
was assessed.
