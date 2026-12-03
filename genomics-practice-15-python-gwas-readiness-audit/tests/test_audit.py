"""Authentic source rows and explicit invalid-input mutations test the audit."""
from collections import Counter
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from audit import (HEADERS,INPUT_NAME,INPUT_HASH,load_source,digest,audit_row,
                   audit_table,neglogp,rounding_interval,wald_neglogp)


class AuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = load_source(ROOT/'data'/INPUT_NAME)
        cls.row = cls.source.iloc[0].to_dict()
        cls.config = json.loads((ROOT/'config/audit.json').read_text())
        cls.result = pd.read_csv(ROOT/'outputs/variant_audit.csv.gz',keep_default_na=False)

    def test_01_source_identity(self):
        self.assertEqual(digest(ROOT/'data'/INPUT_NAME),INPUT_HASH)

    def test_02_source_shape(self):
        self.assertEqual(list(self.source),HEADERS)
        self.assertEqual(len(self.source),100000)

    def test_03_raw_first_record(self):
        self.assertEqual(self.row['SNP'],'rs1000000')
        self.assertEqual(self.row['b'],'1e-04')
        self.assertEqual(self.row['N'],'231410')

    def test_04_record_alignment(self):
        self.assertEqual(self.result.variant_id.tolist(),self.source.SNP.tolist())
        self.assertEqual(self.result.source_row.tolist(),list(range(1,100001)))

    def test_05_reference_not_study_frequency(self):
        metadata = json.loads((ROOT/'data/study_metadata.json').read_text())
        self.assertEqual(metadata['study_effect_allele_frequency']['status'],'missing')
        self.assertNotIn('effect_allele_frequency',self.result.columns)

    def test_06_n_preserved(self):
        valid = self.result.numerically_valid
        np.testing.assert_array_equal(self.result.loc[valid,'sample_size'].astype(float),self.source.loc[valid,'N'].astype(float))

    def test_07_palindrome_flag(self):
        real = self.source[self.source.apply(lambda x:set((x.A1,x.A2)) in [{'A','T'},{'C','G'}],axis=1)].iloc[0].to_dict()
        self.assertIn('palindromic_unresolved',audit_row(real,self.config)['review_reasons'])

    def test_08_nonfinite_rejected(self):
        row = dict(self.row,b='NaN')
        self.assertIn('invalid_numerical_field',audit_row(row,self.config)['fatal_reasons'])

    def test_09_zero_se_rejected(self):
        self.assertIn('invalid_numerical_field',audit_row(dict(self.row,se='0'),self.config)['fatal_reasons'])

    def test_10_zero_p_rejected(self):
        with self.assertRaises(ValueError):neglogp('0')

    def test_11_tiny_p_retains_exponent(self):
        self.assertEqual(neglogp('1e-400'),400.)
        self.assertEqual(audit_row(dict(self.row,p='1e-400'),self.config)['source_neglog10p'],400.)

    def test_12_allele_equality_rejected(self):
        self.assertIn('invalid_snp_alleles',audit_row(dict(self.row,A2=self.row['A1']),self.config)['fatal_reasons'])

    def test_13_noninteger_n_requires_semantic_review(self):
        result = audit_row(dict(self.row,N='1.5'),self.config)
        self.assertIn('fractional_n_semantics',result['review_reasons'])
        self.assertEqual(result['fatal_reasons'],'')

    def test_14_display_precision_interval(self):
        lo,hi = rounding_interval(self.row['b'])
        self.assertAlmostEqual(lo,0.00005)
        self.assertAlmostEqual(hi,0.00015)

    def test_15_wald_sign_invariance(self):
        z = float(self.row['b'])/float(self.row['se'])
        self.assertEqual(wald_neglogp(z),wald_neglogp(-z))

    def test_16_p_review_does_not_change_statistic(self):
        row = dict(self.row,p='1e-100')
        result = audit_row(row,self.config)
        self.assertIn('wald_relation_review',result['review_reasons'])
        self.assertEqual(result['fatal_reasons'],'')
        self.assertEqual(row['p'],'1e-100')

    def test_17_duplicate_keys_fail_both_rows(self):
        duplicate = pd.concat([self.source.iloc[:1],self.source.iloc[:1]],ignore_index=True)
        result = audit_table(duplicate,self.config)
        self.assertTrue(result.fatal_reasons.str.contains('duplicate_allele_key').all())
        self.assertFalse(result.numerically_valid.any())

    def test_18_unrecognized_schema_rejected(self):
        with self.assertRaises(ValueError):audit_table(self.source.drop(columns='N'),self.config)

    def test_19_exclusion_ledger_reconciles(self):
        summary = pd.read_csv(ROOT/'outputs/audit_summary.csv').set_index('metric').value
        self.assertEqual(summary['numerically_valid']+summary['fatal_rows'],100000)

    def test_20_flag_counts_reconcile(self):
        counts = Counter()
        for column in ['fatal_reasons','review_reasons']:
            for value in self.result[column]:counts.update(value.split(';') if value else [])
        saved = pd.read_csv(ROOT/'outputs/flag_counts.csv')
        self.assertEqual(dict(counts),dict(zip(saved.reason,saved.rows)))

    def test_21_metadata_gate_blocks_harmonization(self):
        summary = json.loads((ROOT/'outputs/audit_summary.json').read_text())
        self.assertTrue(summary['harmonization_readiness'].startswith('blocked'))

    def test_22_output_hash_receipt(self):
        state = json.loads((ROOT/'outputs/workflow_state.json').read_text())
        for name,value in state['outputs'].items():self.assertEqual(digest(ROOT/'outputs'/name),value)

    def test_23_dry_run_is_read_only(self):
        with tempfile.TemporaryDirectory() as temp:
            target = Path(temp)/'not-created'
            subprocess.run([sys.executable,str(ROOT/'run_pipeline.py'),'--dry-run','--output',str(target)],check=True,capture_output=True)
            self.assertFalse(target.exists())

    def test_24_verified_resume(self):
        state = ROOT/'outputs/workflow_state.json'
        before = state.stat().st_mtime_ns
        result = subprocess.run([sys.executable,str(ROOT/'run_pipeline.py')],check=True,capture_output=True,text=True)
        self.assertIn('Verified cached outputs',result.stdout)
        self.assertEqual(before,state.stat().st_mtime_ns)


if __name__ == '__main__':
    unittest.main(verbosity=2)
