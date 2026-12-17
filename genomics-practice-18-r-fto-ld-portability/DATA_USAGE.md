# Project 18 data usage

This analysis uses public 1000 Genomes Phase 3 integrated v5a, 20130502 release
genotypes and its population panel on GRCh37. Ten source SNVs and all 2,504
samples were retained; exact record IDs, coordinates, alleles and source links
are provided in README.md and data/provenance.json.

- Official collection: https://www.internationalgenome.org/data-portal/data-collection/phase3
- Official mirror: https://registry.opendata.aws/1000-genomes/
- Terms/reuse: https://www.internationalgenome.org/IGSR_disclaimer/
- Citation: 1000 Genomes Project Consortium (2015), Nature 526:68–74,
  https://doi.org/10.1038/nature15393.

The provider states that 1000 Genomes data are available without embargo and
should be cited appropriately. IGSR also directs users to applicable EMBL-EBI
terms and source-specific rights. No CC license or blanket relicensing right
was asserted for the bundled data. Preserve attribution and source terms in
further use.

Original VCF header and selected text rows were retained, with deterministic
gzip metadata. The panel was copied unchanged. Analysis used ALT-coded alleles;
no risk/protective designation was added. Empirical bootstrap resamples reuse
observed individuals and both phased chromosomes, not invented genotypes.

Source availability and active primary RefSNP status were checked on
14 December 2026. Ten compact NCBI status receipts preserve the checked URLs,
record update identifiers and date. They do not constitute a new clinical
annotation or replace the historical reference assembly.

The source records are public reference genotypes. Public sample identifiers
were used only for an exact panel join. No identifying linkage, confidential
institutional data, phenotype inference or individual-level risk report was
produced. Broad population labels were not used as diagnoses or deterministic
descriptions of individuals.
