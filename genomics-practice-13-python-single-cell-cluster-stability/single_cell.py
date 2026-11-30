"""Sparse single-cell QC, dispersion selection, PCA and stability assessment.

The archive is read without extracting paths. Cell identifiers remain aligned
through every filter. Clusters are descriptive groups, not validated cell types.
"""
import hashlib
import io
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score

SOURCE_URL = 'https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz'
SOURCE_SHA256 = '847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5'
ARCHIVE = 'pbmc3k_filtered_gene_bc_matrices.tar.gz'
SEED = 13013


def load_counts(path):
    """Return cells x genes CSR counts, stable gene IDs and barcodes."""
    payload = Path(path).read_bytes()
    if hashlib.sha256(payload).hexdigest() != SOURCE_SHA256:
        raise ValueError('Source archive SHA-256 mismatch')
    prefix = 'filtered_gene_bc_matrices/hg19/'
    with tarfile.open(fileobj=io.BytesIO(payload), mode='r:gz') as archive:
        def member(name):
            handle = archive.extractfile(prefix + name)
            if handle is None:
                raise ValueError('Missing authoritative archive member: ' + name)
            return handle
        counts = mmread(member('matrix.mtx')).T.tocsr().astype(np.float64)
        genes = pd.read_csv(member('genes.tsv'), sep='\t', header=None,
                            names=['gene_id', 'symbol'])
        barcodes = pd.read_csv(member('barcodes.tsv'), header=None)[0].astype(str).to_numpy()
    validate_counts(counts)
    if counts.shape != (len(barcodes), len(genes)):
        raise ValueError('Matrix and identifiers differ')
    if genes.gene_id.duplicated().any() or len(set(barcodes)) != len(barcodes):
        raise ValueError('Duplicate stable identifiers')
    return counts, genes, barcodes


def validate_counts(counts):
    if not sparse.issparse(counts) or counts.ndim != 2:
        raise ValueError('Expected sparse two-dimensional counts')
    if not np.isfinite(counts.data).all() or (counts.data < 0).any():
        raise ValueError('Counts must be finite and nonnegative')
    if not np.equal(counts.data, np.floor(counts.data)).all():
        raise ValueError('Expected integer molecular counts')


def cell_qc(counts, genes, barcodes):
    totals = np.asarray(counts.sum(axis=1)).ravel()
    detected = np.asarray((counts > 0).sum(axis=1)).ravel()
    mitochondrial = genes.symbol.str.startswith('MT-').to_numpy()
    mito_counts = np.asarray(counts[:, mitochondrial].sum(axis=1)).ravel()
    mito_fraction = np.divide(mito_counts, totals, out=np.zeros_like(totals), where=totals > 0)
    qc = pd.DataFrame({'barcode': barcodes, 'total_umis': totals,
                       'detected_genes': detected, 'mitochondrial_fraction': mito_fraction})
    qc['retained'] = (detected >= 200) & (detected < 2500) & (mito_fraction < .05)
    return qc


def normalize_log(counts):
    """Library-size normalization to 10,000 molecules then natural log1p."""
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError('Cannot normalize an empty cell')
    normalized = sparse.diags(10000. / totals) @ counts
    normalized = normalized.tocsr()
    normalized.data = np.log1p(normalized.data)
    return normalized


def select_features(log_counts, genes, n_features=2000):
    """Rank log-expression dispersion relative to genes of similar mean.

    This explicit mean-bin method is not claimed equivalent to Seurat/Scanpy.
    Ribosomal and mitochondrial genes are excluded from the PCA feature pool.
    """
    mean = np.asarray(log_counts.mean(axis=0)).ravel()
    variance = np.asarray(log_counts.power(2).mean(axis=0)).ravel() - mean ** 2
    dispersion = np.divide(variance, mean, out=np.zeros_like(mean), where=mean > 0)
    detected = np.asarray((log_counts > 0).sum(axis=0)).ravel()
    eligible = (detected >= 3) & ~genes.symbol.str.match(r'^(MT-|RPS|RPL)').to_numpy()
    indices = np.flatnonzero(eligible)
    bins = pd.qcut(mean[indices], 20, labels=False, duplicates='drop')
    score = np.full(len(genes), -np.inf)
    for group in np.unique(bins):
        selected = indices[np.asarray(bins) == group]
        values = dispersion[selected]
        score[selected] = (values - values.mean()) / max(values.std(), 1e-12)
    ranked = np.lexsort((genes.gene_id.to_numpy(), -score))
    chosen = ranked[np.isfinite(score[ranked])][:n_features]
    table = genes.copy()
    table['mean_log_expression'] = mean
    table['dispersion_score'] = np.where(np.isfinite(score), score, np.nan)
    table['selected'] = False
    table.loc[chosen, 'selected'] = True
    return chosen, table


def reduce_dimensions(log_counts, selected, n_components=30):
    # Dense conversion is confined to the selected features (about 42 MB).
    x = log_counts[:, selected].toarray()
    scale = x.std(axis=0)
    x = (x - x.mean(axis=0)) / np.maximum(scale, 1e-12)
    x = np.clip(x, -10, 10)
    pca = PCA(n_components=n_components, svd_solver='randomized', random_state=SEED)
    scores = pca.fit_transform(x)
    return scores, pca


def cluster(scores, k=8, seed=SEED):
    model = KMeans(n_clusters=k, n_init=20, random_state=seed)
    labels = model.fit_predict(scores)
    # Canonical numbering by centroid PC1 makes output labels reproducible.
    order = np.argsort(model.cluster_centers_[:, 0])
    mapping = np.empty(k, dtype=int)
    mapping[order] = np.arange(k)
    return mapping[labels], model


def subsample_stability(scores, baseline, repeats=10):
    """Refit PCA-space clusters on 80% of cells and predict all cells.

    This measures conditional clustering sensitivity; feature selection and PCA
    remain fixed. It does not estimate new-donor biological reproducibility.
    """
    rng = np.random.default_rng(SEED)
    rows = []
    for repeat in range(repeats):
        indices = np.sort(rng.choice(len(scores), int(.8 * len(scores)), replace=False))
        model = KMeans(n_clusters=8, n_init=20, random_state=SEED + repeat)
        model.fit(scores[indices])
        labels = model.predict(scores)
        heldout = np.ones(len(scores), dtype=bool)
        heldout[indices] = False
        rows.append({'repeat': repeat + 1, 'fitted_cells': len(indices),
                     'ari_all': adjusted_rand_score(baseline, labels),
                     'ari_omitted': adjusted_rand_score(baseline[heldout], labels[heldout])})
    return pd.DataFrame(rows)
