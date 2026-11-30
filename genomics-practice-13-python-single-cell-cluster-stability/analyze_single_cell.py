#!/usr/bin/env python3
"""Run the complete offline analysis of the pinned 10x PBMC matrix."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score, silhouette_score
from threadpoolctl import threadpool_limits

from single_cell import (ARCHIVE, SEED, load_counts, cell_qc, normalize_log,
                         select_features, reduce_dimensions, cluster, subsample_stability)

ROOT = Path(__file__).resolve().parent
MARKERS = ['CD3D', 'IL7R', 'MS4A1', 'CD79A', 'NKG7', 'GNLY', 'LYZ', 'S100A8', 'FCGR3A', 'PPBP']


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    counts, genes, barcodes = load_counts(ROOT / 'data' / ARCHIVE)
    qc = cell_qc(counts, genes, barcodes)
    keep = qc.retained.to_numpy()
    filtered = counts[keep]
    log_counts = normalize_log(filtered)
    selected, feature_table = select_features(log_counts, genes)
    scores, pca = reduce_dimensions(log_counts, selected)
    labels, _ = cluster(scores)
    embedding = pd.DataFrame(scores, columns=[f'PC{i+1}' for i in range(scores.shape[1])])
    embedding.insert(0, 'barcode', barcodes[keep])
    embedding['cluster'] = labels
    pd.DataFrame({'component': np.arange(1, 31), 'explained_variance_ratio': pca.explained_variance_ratio_}).to_csv(output / 'pca_variance.csv', index=False)
    qc.to_csv(output / 'cell_quality.csv', index=False)
    embedding.to_csv(output / 'cell_embedding.csv', index=False)
    feature_table.to_csv(output / 'gene_features.csv', index=False)
    loadings = genes.iloc[selected].copy()
    for i in range(5):
        loadings[f'PC{i+1}_loading'] = pca.components_[i]
    loadings.to_csv(output / 'pca_loadings.csv', index=False)

    grid = []
    for pcs in (10, 20, 30):
        for k in (6, 8, 10):
            candidate, _ = cluster(scores[:, :pcs], k=k)
            grid.append({'pcs': pcs, 'k': k, 'ari_to_primary': adjusted_rand_score(labels, candidate),
                         'silhouette': silhouette_score(scores[:, :pcs], candidate, sample_size=1000, random_state=SEED)})
    grid = pd.DataFrame(grid)
    grid.to_csv(output / 'parameter_sensitivity.csv', index=False)
    stability = subsample_stability(scores, labels)
    stability.to_csv(output / 'subsample_stability.csv', index=False)
    correlations = []
    for i in range(5):
        for field in ('total_umis', 'detected_genes', 'mitochondrial_fraction'):
            correlations.append({'component': i+1, 'qc_field': field,
                                 'spearman_rho': spearmanr(scores[:, i], qc.loc[keep, field]).statistic})
    pd.DataFrame(correlations).to_csv(output / 'pca_quality_correlations.csv', index=False)

    marker_rows = []
    for symbol in MARKERS:
        idx = np.flatnonzero(genes.symbol.to_numpy() == symbol)
        if len(idx) != 1:
            raise ValueError('Marker must have a unique source mapping: ' + symbol)
        expression = log_counts[:, idx[0]].toarray().ravel()
        for label in np.unique(labels):
            x = expression[labels == label]
            marker_rows.append({'cluster': label, 'symbol': symbol, 'mean_log_expression': x.mean(),
                                'fraction_detected': (x > 0).mean()})
    markers = pd.DataFrame(marker_rows)
    markers.to_csv(output / 'marker_descriptions.csv', index=False)
    sizes = pd.Series(labels).value_counts().sort_index().rename_axis('cluster').reset_index(name='cells')
    sizes.to_csv(output / 'cluster_sizes.csv', index=False)
    summary = {'source_cells': counts.shape[0], 'source_genes': counts.shape[1],
               'retained_cells': int(keep.sum()), 'excluded_cells': int((~keep).sum()),
               'selected_genes': len(selected), 'primary_clusters': 8,
               'pca_30_explained_variance': float(pca.explained_variance_ratio_.sum()),
               'mean_subsample_ari': float(stability.ari_all.mean()),
               'min_subsample_ari': float(stability.ari_all.min()),
               'mean_omitted_cell_ari': float(stability.ari_omitted.mean())}
    (output / 'analysis_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    ax = axes[0, 0]
    ax.scatter(qc.detected_genes, 100*qc.mitochondrial_fraction, c=np.where(keep, '#147d92', '#c74747'), s=5, alpha=.5)
    ax.axvline(2500, color='gray', lw=1); ax.axhline(5, color='gray', lw=1)
    ax.set(xlabel='Detected genes per barcode', ylabel='Mitochondrial counts (%)', title='Source barcode quality')
    ax = axes[0, 1]
    scatter = ax.scatter(scores[:, 0], scores[:, 1], c=labels,
                         cmap=matplotlib.colormaps['tab10'].resampled(8),
                         s=5, alpha=.6, vmin=-.5, vmax=7.5)
    ax.set(xlabel='PC1', ylabel='PC2', title='Primary groups in two-dimensional projection')
    fig.colorbar(scatter, ax=ax, ticks=range(8), label='Descriptive cluster')
    ax = axes[1, 0]
    matrix = markers.pivot(index='cluster', columns='symbol', values='mean_log_expression').reindex(columns=MARKERS)
    im = ax.imshow(matrix, aspect='auto', cmap='viridis')
    ax.set_xticks(range(len(MARKERS)), MARKERS, rotation=55, ha='right')
    ax.set(ylabel='Descriptive cluster', title='Prespecified marker expression (no cell-type assignment)')
    fig.colorbar(im, ax=ax, label='Mean log-normalized counts')
    ax = axes[1, 1]
    ax.plot(stability.repeat, stability.ari_all, 'o-', label='All cells')
    ax.plot(stability.repeat, stability.ari_omitted, 's--', label='Omitted cells')
    ax.set(xlabel='80% subsample refit', ylabel='Adjusted Rand index', ylim=(0, 1.02), title='Conditional clustering stability')
    ax.legend(frameon=False)
    fig.savefig(output / 'single_cell_stability.png', dpi=170)
    fig.savefig(output / 'single_cell_stability.svg', metadata={'Date': None})
    # Normalize SVG whitespace for Git after each export.
    svg_path = output / 'single_cell_stability.svg'
    svg_text = svg_path.read_text(encoding='utf-8')
    svg_path.write_text(
        '\n'.join(line.rstrip() for line in svg_text.splitlines()).rstrip('\n') + '\n',
        encoding='utf-8',
    )
    plt.close(fig)
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT / 'outputs')
    with threadpool_limits(limits=1):
        main(parser.parse_args().output)
