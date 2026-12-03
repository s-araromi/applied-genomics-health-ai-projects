# Project 15 analysis plan

Status: executed and validated within the stated scope.

Primary scope: first 100,000 unchanged source-order GIANT 2015 European-ancestry
BMI records. Primary outcome: an auditable numerical/review ledger and a
field-specific downstream-readiness decision.

Prespecified checks: source hashes; source schema; finite/ranged values;
distinct valid SNP alleles; duplicate keys; reference-frequency semantics;
fractional and low N; palindromes; displayed-precision Wald comparison; missing
assembly/coordinate/effect/sample metadata.

Primary thresholds: N<200,000 for review, not exclusion; log10-p interval gap
>0.1 for review, not rejection. Sensitivity thresholds are recorded separately.

Excluded branches: individual-level QC, association fitting, reference alignment,
LD-based independence, new locus discovery, fine-mapping, PRS and MR. Those
branches lack required inputs and are explicitly not executed.

The first audit exposed a distinction between numerical validity and fractional
N/missing external frequency. The implementation preserves these valid source
values and flags their semantics. This is a documented audit refinement rather
than substitution or deletion of inconvenient source records.
