# Project 15 validation record

Status: executed and validated on 23 November 2026.

The source-order subset was reconstructed from the pinned complete 35,869,809-byte
GIANT source and matched the bundled gzip SHA-256. Analytical inputs are genuine
published association rows. Software-test mutations are isolated and labelled.

Python 3.12.14 with the exact requirements executed the read-only plan, full
bounded workflow and verified resume. All 24 automated tests passed. The suite
covers source identity, raw values, row alignment, external-frequency semantics,
N preservation, valid/invalid field rules, palindromes, extreme p-value handling,
display precision, duplicate rules, metadata holds, output hashes and read-only
execution behaviour.

A separate clean run reproduced nine ledger/table/JSON/report files
byte-for-byte. Plots were inspected visually. No cross-platform byte identity is
claimed for renderer-specific SVG metadata or the full workflow receipt.
An output in the separate rerun directory was deliberately altered. The
workflow rejected that cache receipt, reran the stages and restored the
analytical results; all nine analytical files again matched the primary run.

The input is limited to the first 100,000 records. There are zero fatal failures
under the implemented numerical rules and 25,920 rows with review flags.
Automated harmonization remains blocked by missing or unresolved prerequisites.
No association study, clinical prediction model or causal analysis was fitted.

Commands in README and ANALYSIS_WORKFLOW.md reproduce the validated work.
Execution on the user's Mac and repository import remain pending.
