"""Tests use the authentic source matrix and derived outputs, not invented data."""
import hashlib
import json
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from single_cell import (ARCHIVE, SOURCE_SHA256, load_counts, cell_qc, normalize_log,
                         validate_counts, select_features, reduce_dimensions, cluster)


class TestSingleCell(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.counts, cls.genes, cls.barcodes = load_counts(ROOT / 'data' / ARCHIVE)
        cls.qc = cell_qc(cls.counts, cls.genes, cls.barcodes)
        cls.filtered = cls.counts[cls.qc.retained.to_numpy()]
        cls.log_counts = normalize_log(cls.filtered)
        cls.selected, cls.features = select_features(cls.log_counts, cls.genes)
        with threadpool_limits(limits=1):
            cls.scores, cls.pca = reduce_dimensions(cls.log_counts, cls.selected)
            cls.labels, _ = cluster(cls.scores)

    def test_01_source_digest(self):
        self.assertEqual(hashlib.sha256((ROOT/'data'/ARCHIVE).read_bytes()).hexdigest(), SOURCE_SHA256)

    def test_02_source_dimensions(self):
        self.assertEqual(self.counts.shape, (2700, 32738))

    def test_03_unique_source_identifiers(self):
        self.assertEqual(len(set(self.barcodes)), 2700)
        self.assertFalse(self.genes.gene_id.duplicated().any())

    def test_04_qc_counts(self):
        self.assertEqual(int(self.qc.retained.sum()), 2638)
        self.assertTrue(((self.qc.mitochondrial_fraction >= 0) & (self.qc.mitochondrial_fraction <= 1)).all())

    def test_05_alignment(self):
        saved = pd.read_csv(ROOT/'outputs'/'cell_embedding.csv')
        self.assertEqual(saved.barcode.tolist(), self.barcodes[self.qc.retained.to_numpy()].tolist())

    def test_06_normalization_mass(self):
        unlogged = self.log_counts.copy()
        unlogged.data = np.expm1(unlogged.data)
        np.testing.assert_allclose(np.asarray(unlogged.sum(axis=1)).ravel(), 10000, rtol=1e-12)

    def test_07_negative_counts_rejected(self):
        changed = self.counts[:2, :].copy()
        changed.data[0] = -1
        with self.assertRaises(ValueError):
            validate_counts(changed)

    def test_08_fractional_counts_rejected(self):
        changed = self.counts[:2, :].copy()
        changed.data[0] = .5
        with self.assertRaises(ValueError):
            validate_counts(changed)

    def test_09_zero_library_rejected(self):
        with self.assertRaises(ValueError):
            normalize_log(self.counts[:1, :] * 0)

    def test_10_feature_pool(self):
        self.assertEqual(len(self.selected), 2000)
        self.assertFalse(self.genes.iloc[self.selected].symbol.str.match(r'^(MT-|RPS|RPL)').any())

    def test_11_pca_reproduction(self):
        saved = pd.read_csv(ROOT/'outputs'/'cell_embedding.csv')
        np.testing.assert_allclose(saved[[f'PC{i+1}' for i in range(30)]], self.scores, atol=1e-8)

    def test_12_cluster_reproduction(self):
        saved = pd.read_csv(ROOT/'outputs'/'cell_embedding.csv')
        self.assertEqual(adjusted_rand_score(saved.cluster, self.labels), 1.)

    def test_13_cluster_size_reconciliation(self):
        sizes = pd.read_csv(ROOT/'outputs'/'cluster_sizes.csv')
        self.assertEqual(sizes.cells.sum(), 2638)
        self.assertEqual(len(sizes), 8)

    def test_14_primary_sensitivity_identity(self):
        grid = pd.read_csv(ROOT/'outputs'/'parameter_sensitivity.csv')
        self.assertEqual(len(grid), 9)
        self.assertAlmostEqual(grid.loc[(grid.pcs == 30) & (grid.k == 8), 'ari_to_primary'].iloc[0], 1)

    def test_15_marker_coverage(self):
        markers = pd.read_csv(ROOT/'outputs'/'marker_descriptions.csv')
        self.assertEqual(markers.shape[0], 80)
        self.assertTrue(markers.fraction_detected.between(0, 1).all())

    def test_16_summary_reconciliation(self):
        summary = json.loads((ROOT/'outputs'/'analysis_summary.json').read_text())
        stability = pd.read_csv(ROOT/'outputs'/'subsample_stability.csv')
        self.assertEqual(len(stability), 10)
        self.assertAlmostEqual(summary['mean_subsample_ari'], stability.ari_all.mean())
        self.assertEqual(summary['source_cells'] - summary['excluded_cells'], summary['retained_cells'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
