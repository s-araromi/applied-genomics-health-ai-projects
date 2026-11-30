# Data usage and attribution

Project 12 uses a disclosed 44-record subset of the **MIT-BIH Arrhythmia
Database, version 1.0.0**, hosted by PhysioNet. The dataset is open access under
the [Open Data Commons Attribution License v1.0](https://opendatacommons.org/licenses/by/1-0/).

The authoritative dataset record is:

- https://physionet.org/content/mitdb/1.0.0/
- DOI: https://doi.org/10.13026/C2F305

The analysis excludes paced-dominant records 102, 104, 107, and 217. It uses
the named records in `data/record_partitions.csv`; every downloaded `.hea`,
`.dat`, and `.atr` file is pinned by byte size and SHA-256 digest in
`data/source_manifest.csv`.

The bundled `data/beat_features.csv.gz` is a derived analytical table rather
than a substitute dataset. It contains feature values extracted from the pinned
genuine waveforms and expert-reviewed annotations. The source recordings remain
attributable to their database creators and PhysioNet. The analysis does not
contain names, contact details, or newly linked identifiers.

Required citations are documented in the project README. Reusers should retain
source attribution, cite the database and PhysioNet, describe any additional
record exclusions or label mappings, and avoid interpreting the curated sample
as a prevalence survey.
