# Project 13: Single-Cell PBMC Cluster Stability

## Project overview

This project assessed the stability of unsupervised cellular groupings in the
10x Genomics PBMC3k dataset. A sparse count matrix was subjected to barcode
quality assessment, library-size normalization, feature selection, principal
component analysis (PCA), and K-means clustering. Parameter changes and cell
subsampling quantified how strongly the observed groups depended on analytical
choices.

## Analytical question

How consistent are eight descriptive groups of peripheral blood mononuclear
cells when the number of principal components changes or 20% of cells are
omitted from cluster fitting?

## Biological context

Peripheral blood contains heterogeneous immune cells. Single-cell RNA
sequencing measures molecular counts for each cell barcode, allowing expression
patterns to be compared without averaging all cells together. Differences in
capture efficiency, mitochondrial RNA content, and sequencing depth can also
contribute to apparent cellular structure.

## Data source

- Dataset: [3k PBMCs from a Healthy Donor](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0).
- Provider: 10x Genomics; published 26 May 2016.
- Release: Cell Ranger 1.1.0; source reference directory hg19.
- Original file: [filtered gene-barcode archive](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz).
- Scope: the complete provider-filtered matrix, 32,738 gene records and 2,700
  cell barcodes from one healthy donor.
- License: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The archive is included unchanged. Raw sequencing reads and unfiltered droplets
are outside this project's scope. The molecular counts were not generated or
substituted.

## Reference or data-quality assessment

The provider's release page and original archive were accessible on **9 November
2026**; the release was not marked withdrawn or suppressed. The original
7,621,991-byte archive has SHA-256
`847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`.

The loader checks this digest, matrix dimensions, integer nonnegative counts,
unique stable gene identifiers, and unique barcodes. It reads archive members
directly without extracting file paths. Matrix rows remain explicitly linked to
their barcodes after filtering. The historical gene symbols and hg19 mapping
were retained without silently upgrading the reference.

## Data usage

The original data remain attributable to 10x Genomics under CC BY 4.0. This
project supplies derived analyses and documents modifications. It contains no
names or linked clinical identifiers. One donor cannot support population,
disease, or ancestry conclusions.

## Methods

Cells were retained with at least 200 and fewer than 2,500 detected genes and
less than 5% mitochondrial counts. Genes with fewer than three expressing cells
were ineligible for PCA feature selection. Counts were normalized to 10,000 per
cell and transformed with natural log1p. Two thousand genes were ranked using
dispersion standardized within 20 mean-expression bins; mitochondrial and
ribosomal symbols were excluded from this feature pool.

Selected features were standardized, clipped to [-10, 10], and reduced to 30
principal components with a fixed seed. The primary K-means model used eight
clusters and 20 initializations. Cluster numbers were ordered by their PC1
centroids solely to stabilize reporting.

A prespecified grid compared 10/20/30 PCs and 6/8/10 clusters. Ten refits used
80% of cells and predicted groups for all cells. Adjusted Rand index (ARI)
compared assignments with the primary groups; ARI equals one for identical
partitions and is adjusted for agreement expected by chance. This refitting
retained the original features and PCA basis.

Ten prespecified immune marker genes were summarized descriptively. No marker
hypothesis tests or definitive cell-type assignments were performed.

## Results

- Source matrix: **2,700 cells × 32,738 genes**.
- Retained cells: **2,638**; excluded cells: **62**.
- PCA features: **2,000**; 30 PCs explained **12.48%** of standardized feature variance.
- Primary groups: **8**, ranging from **13 to 1,151 cells**.
- Mean ARI across ten subsample refits: **0.986**; minimum: **0.963**.
- Mean ARI restricted to omitted cells: **0.987**.
- At eight clusters, 10-PC and 20-PC assignments had ARI **0.997** and **0.998**
  against the 30-PC primary grouping.
- Across the complete parameter grid, ARI ranged from **0.639 to 1.000**.
- PC5 correlated with total molecular counts at Spearman rho **0.280**.

All results above were computed from the bundled original archive. The 16
automated tests passed, including independent reconstruction of the embedding
and cluster assignments.

## Interpretation

The primary eight-group solution was consistent under cell subsampling and
changes in PC count. Changing the requested number of clusters had a larger
effect, particularly at ten groups. Stability therefore supports the
repeatability of this particular partition without proving that eight is the
biologically correct number of cell populations.

The small groups and descriptive marker patterns require further investigation.
Residual association between PCs and molecular depth also warrants caution.
Marker expression can guide future annotation but does not substitute for
independent cell-type evidence.

## Output files

- `cell_quality.csv`: all source barcodes, QC measurements and retention flags.
- `gene_features.csv`: gene identities, dispersion ranking and selection.
- `cell_embedding.csv`: retained barcodes, 30 PCs and primary groups.
- `pca_variance.csv` and `pca_loadings.csv`: explained variance and first five
  component feature loadings.
- `parameter_sensitivity.csv`: nine parameter combinations and silhouette scores.
- `subsample_stability.csv`: all-cell and omitted-cell ARI for ten refits.
- `pca_quality_correlations.csv`: associations between PCs and QC measurements.
- `marker_descriptions.csv`: marker means and detection fractions by group.
- `cluster_sizes.csv` and `analysis_summary.json`: reconciled results.
- `single_cell_stability.png` and `.svg`: quality, embedding, markers and stability.

All listed outputs are in `outputs/`.

## Reproducibility

Tested with Python 3.12.14 and the exact dependencies in `requirements.txt`.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -m unittest discover -s tests -v
python3 analyze_single_cell.py
```

The bundled archive supports offline analysis. `python3 retrieve_data.py`
verifies it or downloads the identical versioned source if absent. A full run
takes approximately one minute on the validation host. See
`ANALYSIS_WORKFLOW.md` for complete methods and verification details.

## Technical competencies demonstrated

Sparse Matrix Market parsing; molecular count validation; barcode QC; aligned
identifier filtering; library normalization; mean-adjusted dispersion selection;
PCA; interpretable unsupervised models; conditional subsampling stability;
parameter sensitivity; descriptive marker analysis; numerical reproducibility;
source hashing; automated testing; scientific reporting.

## Limitations

One donor, one historical chemistry, and provider-filtered barcodes constrain
generalizability. The data do not permit new-donor validation or assessment of
empty-droplet recovery. Doublets and ambient RNA were not explicitly modelled;
high-feature filtering is only a proxy. The upper feature and mitochondrial
thresholds may remove legitimate cells.

K-means assumes compact Euclidean groups and the selected number of clusters is
an analytical choice. The 80% refits hold feature selection and PCA fixed,
measuring conditional clustering sensitivity rather than whole-pipeline or
biological reproducibility. Neither ARI nor silhouette scores measure cell-type
accuracy. The PCA variance denominator covers the selected standardized feature
matrix, not the original complete count matrix. Cells are not independent donors
and no population-level tests were performed.

## References

1. 10x Genomics. 3k PBMCs from a Healthy Donor. Cell Ranger 1.1.0; 2016.
   Dataset and archive links above; accessed 9 November 2026.
2. Zheng GXY et al. Massively parallel digital transcriptional profiling of
   single cells. Nature Communications. 2017;8:14049.
   https://doi.org/10.1038/ncomms14049
3. Hubert L, Arabie P. Comparing partitions. Journal of Classification.
   1985;2:193–218. https://doi.org/10.1007/BF01908075
