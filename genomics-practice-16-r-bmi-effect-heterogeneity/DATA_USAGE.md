# Project 16 data usage

Dataset: GIANT Consortium, GWAS Anthropometric 2015 BMI summary statistics,
Men Only and Women Only, associated with Locke et al. (2015),
Nature 518:197–206, DOI [10.1038/nature14177](https://doi.org/10.1038/nature14177).

- [Provider release and citation terms](https://giant-consortium.web.broadinstitute.org/index.php/GIANT_consortium_data_files)
- [Men Only file](https://giant-consortium.web.broadinstitute.org/images/7/7b/Men_SNP_gwas_mc_merge_nogc.tbl.uniq.gz)
- [Women Only file](https://giant-consortium.web.broadinstitute.org/images/0/0d/Women_SNP_gwas_mc_merge_nogc.tbl.uniq.gz)
- [Provider data dictionary](https://giant-consortium.web.broadinstitute.org/images/b/b9/Data_File_Description_2012-2015_GIANT_GWAS_Summary_Statistics.docx)
- [Original author manuscript](https://www.pure.ed.ac.uk/ws/files/20145922/Genetic_studies_of_body_mass_index_yield_new_insights_for_obesity_biology.pdf)

The provider publicly releases summary data for examining anthropometric
associations and requests citation of the relevant publication. No explicit
Creative Commons license is stated for these files on the checked release page;
this project does not assign one or claim unrestricted relicensing. Retain this
attribution and recheck provider terms before further redistribution. Any future
repository code license must exclude third-party data unless their terms permit it.

Both exact downloads and the dictionary were accessible on 30 November 2026.
The release page still linked both records; no withdrawal or suppression notice
for these files was observed. This is a file-based public release, with no
versioned NCBI accession. SHA-256 values in data/source_manifest.json identify
the exact retrieved bytes. Historical rsIDs are used as source join keys;
current dbSNP merge/withdrawal status was not re-annotated for every variant.

The supplied files contain only unchanged, genuine source rows. Men: first
100,000 data rows out of 2,477,630. Women: all 99,937 rows matching those SNP
IDs, from 2,494,584 full-source rows. Header and row bytes were preserved.
The subset is source-order-selected, not representative or genome-wide.
The full downloads total approximately 71 MB compressed and are not bundled.

The provider withholds study allele frequencies to reduce identification risk.
Freq1.Hapmap is a reference frequency, not study EAF. No individual data,
reidentification, clinical decision or model of a person's health is involved.
Provider men/women strata are retained as historical labels; individual sex,
gender identity and classification procedures cannot be assessed from these files.
