# Project 13 analysis workflow

## Data provenance and scope

The exact 10x Genomics Cell Ranger 1.1.0 PBMC3k filtered gene-barcode archive is
bundled in data/. source_manifest.json records its versioned URL, digest, size,
license, reference directory and access date. Retrieval accepts an existing file
only when its digest matches and never silently replaces a mismatched source.

The full provider-filtered matrix is included, not a selection of favourable
cells or genes. There is no donor-level clinical endpoint. The provider describes
one healthy donor and 2,700 detected cells. The dataset page remained active on
9 November 2026 and explicitly states CC BY 4.0.

## Code and data flow

retrieve_data.py -> original archive -> single_cell.load_counts -> count matrix,
stable Ensembl IDs, historical symbols and barcodes -> cell_qc -> retained
barcodes -> normalize_log -> select_features -> reduce_dimensions -> primary
clusters -> parameter grid and subsampling -> marker summaries and figures.

The source matrix is transposed from genes × cells into cells × genes once.
SciPy CSR matrices retain sparsity through QC and normalization. Only the
2,638 × 2,000 selected-feature matrix is made dense, using approximately 42 MB
before intermediate arrays. No archive file paths are extracted.

## Quality filters and endpoint

There is no supervised endpoint. The primary objects are barcode-level count
profiles and descriptive cluster assignments.

Barcode QC measures total unique molecular identifier (UMI) counts, detected
genes and the fraction of counts mapped to symbols beginning MT-. The retained
range is 200 <= detected genes < 2,500 and mitochondrial fraction < 0.05.
All source cells remain in cell_quality.csv with an explicit Boolean flag.
Missing or duplicate stable identifiers cause a failure.

A UMI count estimates captured molecules, not exact cellular RNA abundance.
Sequencing depth, capture efficiency and biological size all affect counts.

## Normalization and feature selection

Each retained cell is divided by its total counts, multiplied by 10,000, and
transformed using the natural logarithm log(1+x). Zero entries remain zero.
Tests invert log1p and verify the 10,000-count normalization mass.

Feature selection uses variance/mean of log-normalized expression. Among genes
detected in at least three retained cells, mitochondrial and ribosomal symbols
(MT-, RPS, RPL prefixes) are excluded. Twenty quantile bins of mean expression
are formed; dispersion is standardized within each bin. The top 2,000 finite
scores are selected with stable gene ID as a tie breaker. This explicit method
is not claimed equivalent to Scanpy or Seurat implementations.

## PCA and primary clustering

Selected columns are centred and divided by population standard deviation,
then clipped to [-10,10]. PCA uses randomized SVD with seed 13013 and 30
components. K-means uses k=8 and 20 initializations. Labels are canonicalized by
ascending centroid PC1 so that numbering is reproducible; numbers have no
biological rank.

PCA loadings are recorded for the first five components. The 30-component
explained variance fraction refers to this selected and scaled feature matrix.
The two-dimensional plot displays PC1 and PC2 only; it is not the full space
used for clustering.

## Parameter and subsampling assessment

The fixed grid includes 10, 20 and 30 PCs crossed with 6, 8 and 10 clusters.
Each partition is compared with primary assignments using adjusted Rand index.
Silhouette scores use a fixed random sample of 1,000 cells. Comparing
silhouettes across dimensions is descriptive and cannot establish a true
number of biological populations.

Ten 80% cell subsets are sampled without replacement with seed 13013.
K-means is refitted in the fixed 30-PC representation, then assigns all cells,
including those omitted from fitting. Both all-cell and omitted-cell ARI are
reported. This design measures clustering sensitivity conditional on fixed QC,
features and PCA; it does not measure uncertainty of the entire pipeline.
Repeated use of the same cells prevents interpretation as independent replication.

## Marker interpretation and technical associations

The prespecified panel is CD3D, IL7R, MS4A1, CD79A, NKG7, GNLY, LYZ, S100A8,
FCGR3A and PPBP. Each symbol must map to exactly one source gene record.
Mean log-normalized expression and fraction detected are summarized for every
group. These are descriptive checks rather than cluster-defining statistical
tests, cell-type ground truth or post hoc claims of independent validation.

Spearman correlations between the first five PCs and UMI counts, detected
genes and mitochondrial fraction identify potential residual technical
structure. These correlations do not identify causal effects.

## Verified results and reconciliation

The 2,700 × 32,738 input matrix yielded 2,638 retained cells and 62 exclusions.
Thirty PCs over 2,000 selected genes explained 12.48% of scaled feature variance.
The primary eight groups ranged from 13 to 1,151 cells.

Mean all-cell subsample ARI was 0.986, minimum 0.963, and mean omitted-cell ARI
was 0.987. Eight-cluster solutions with 10 and 20 PCs agreed closely with the
primary partition (ARI 0.997 and 0.998), while the full grid ranged from 0.639 to
1.000. These statements summarize numerical results rather than cell-type accuracy.

## Reproduction

Use Python 3.12 and the exact requirements:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 retrieve_data.py
python3 analyze_single_cell.py
python3 -m unittest discover -s tests -v
```

For a separate clean run:

```bash
python3 analyze_single_cell.py --output rerun_outputs
```

Compare analytical CSV and JSON bytes. Plot renderer metadata can vary across
platforms, and cluster/PCA floating-point results can vary with dependency or
BLAS versions; exact reproducibility was tested in the recorded environment.
Numerical test tolerances are 1e-8 for the reconstructed embedding and ARI=1
for the partition, where arbitrary cluster numbering is irrelevant.

## Automated validation

Sixteen tests cover archive identity, matrix shape, uniqueness, QC retention,
barcode alignment, normalization conservation, invalid counts, empty libraries,
feature exclusions, embedding reconstruction, partition reconstruction, cluster
sizes, grid identity, marker coverage and summary reconciliation. Test values
come from the original matrix. Mutated source copies used for invalid-input
tests are validation fixtures, not analytical data.

## Limitations and next scientific decisions

A future independent donor and chemistry would permit a meaningful
transportability assessment. Whole-pipeline resampling would additionally
require refitting feature selection and PCA for each subset. Doublet detection
and ambient-RNA estimation require further methods and source information.
Small descriptive groups warrant review before any cell-type assignment.
