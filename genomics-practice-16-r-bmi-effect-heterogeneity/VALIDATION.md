# Project 16 validation record

Status: executed and validated on 30 November 2026.

## Source and subset checks

The provider release page, two complete downloads and dictionary were checked.
Complete-source SHA-256 values matched the pins in source_manifest.json.
Men: 2,477,630 full rows, 100,000 retained. Women: 2,494,584 full rows,
99,937 retained after the complete matching scan.

An independent reconstruction from the pinned complete files reproduced the
bundled subset SHA-256 values. The first reconstruction exposed a cross-mount
atomic-replacement problem; staging was moved beside the destination and the
complete reconstruction then passed. No replacement dataset was used.

## Executed environment

R 4.6.0, webR 0.6.1, wasm32-unknown-emscripten; base packages plus tools.
Python 3.12.14 standard library performed independent verification.
No native R executable was available in this environment. The supplied native
Rscript commands are reproducibility instructions, not a claim of desktop testing.

## Analytical checks

- 22 automated R analytical checks passed on genuine source records and
  explicitly transformed/error-case representations of those records.
- 7 R workflow integration checks passed in a temporary copy: read-only plan,
  initial output publication, verified resume, corrupted-output refusal,
  forced numerical regeneration, invalid-configuration refusal and changed-input refusal.
- 5 Python retrieval/data-integrity tests passed.
- Independent Python computation agreed with all 84,344 primary R contrasts,
  BH q-values, conservative rounding p-values, all covariance scenario counts
  and high-coverage BH counts; audit/result coverage and receipt hashes passed.
- Forced regeneration reproduced the numerical CSV bytes in the same runtime.
  Renderer-specific SVG bytes and session metadata are not claimed portable.
- The four-panel SVG was rendered and visually inspected for labels, figure
  boundaries, footer spacing and consistency with numerical counts.

Primary result: zero BH q<0.05 variants among 84,344 eligible pairs.
At rho=+0.10, the separately adjusted high-coverage family yielded two signals;
this conditional result was disclosed in the project and stakeholder reports.
No full-genome, independent-locus, causal or clinical validation was performed.

## Outstanding limits

Native R execution, current per-variant dbSNP-status review, cohort-level
cross-stratum covariance verification, full-release inference and independent
replication remain unperformed. A matching cache verifies bytes and does not
establish execution on a different computer.

The delivery importer was tested separately. Import into the user's real
checkout and external Git operations remain pending.
