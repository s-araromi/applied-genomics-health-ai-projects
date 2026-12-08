"""Checks use genuine source records or their declared error-case representations."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import analysis as a
import run_pipeline as workflow
from retrieve_data import sha, SHA256
from verify_results import verify


class AnalysisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw,cls.x,cls.y,cls.groups=a.load_data(ROOT/"data/uci336.csv")

    def test_source_pin(self):
        self.assertEqual(sha(ROOT/"data/uci336.csv"),SHA256)

    def test_outcomes_and_rows(self):
        self.assertEqual(len(self.y),400)
        self.assertEqual(int(self.y.sum()),250)
        self.assertEqual(set(np.unique(self.y)),{0,1})

    def test_predictor_boundary(self):
        self.assertEqual(self.x.columns.tolist(),a.FEATURES)
        self.assertNotIn("class",self.x.columns)
        self.assertNotIn("row_id",self.x.columns)

    def test_native_missingness(self):
        z=a.representation(self.x,"missingness_only")
        np.testing.assert_array_equal(z.to_numpy(),self.x.isna().astype(float).to_numpy())

    def test_renal_ablation(self):
        z=a.representation(self.x,"without_urea_creatinine")
        self.assertEqual(z.shape[1],9)
        self.assertNotIn("sc",z.columns)
        self.assertNotIn("bu",z.columns)

    def test_outer_group_disjointness(self):
        pairs=a.splits(self.y,self.groups,5,20261207)
        self.assertEqual(sorted(np.concatenate([b for _,b in pairs]).tolist()),list(range(400)))
        for train,test in pairs:
            self.assertFalse(set(self.groups[train]) & set(self.groups[test]))

    def test_preprocessing_training_only(self):
        train,_=a.splits(self.y,self.groups,5,20261207)[0]
        model=a.pipeline().fit(self.x.iloc[train],self.y[train])
        np.testing.assert_allclose(model["impute"].statistics_,self.x.iloc[train].median().to_numpy())
        imputed=model["impute"].transform(self.x.iloc[train])
        np.testing.assert_allclose(model["scale"].mean_,imputed.mean(axis=0))
        self.assertEqual(model["model"].n_features_in_,11)

    def test_changed_source_refused(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/"changed.csv"
            path.write_bytes((ROOT/"data/uci336.csv").read_bytes()+b"\n")
            with self.assertRaises(ValueError):
                a.load_data(path)

    def test_output_independent_verification(self):
        verify()

    def test_output_probabilities(self):
        p=pd.read_csv(ROOT/"outputs/predictions.csv")
        self.assertTrue(p.probability.between(0,1).all())
        self.assertFalse(p.duplicated(["repeat","model","row_id"]).any())
        self.assertEqual(set(p.model),set(a.MODELS))

    def test_subgroup_accounting(self):
        d=pd.read_csv(ROOT/"outputs/subgroup_metrics.csv")
        self.assertTrue(d.groupby(["repeat","model"]).n.sum().eq(400).all())

    def test_tuning_choices(self):
        d=pd.read_csv(ROOT/"outputs/tuning.csv")
        self.assertTrue(d.loc[d.model!="prevalence","C"].isin([.01,.1,1,10]).all())

    def test_receipt_cache(self):
        self.assertTrue(workflow.check_receipt())

    def test_workflow_dry_run_and_corruption(self):
        # A temporary project copy exercises checks without altering delivered results.
        import shutil
        with tempfile.TemporaryDirectory() as temp:
            target=Path(temp)/"project"
            shutil.copytree(ROOT,target,ignore=shutil.ignore_patterns("__pycache__"))
            with patch.object(workflow,"ROOT",target):
                before={p.relative_to(target).as_posix():sha(p) for p in target.rglob("*") if p.is_file()}
                workflow.run(dry=True)
                after={p.relative_to(target).as_posix():sha(p) for p in target.rglob("*") if p.is_file()}
                self.assertEqual(before,after)
                path=target/"outputs/summary_tampered.txt"
                path.write_text("Error-case marker; not analytical data.")
                self.assertFalse(workflow.check_receipt())
                with self.assertRaises(ValueError):
                    workflow.run()

if __name__=="__main__":
    unittest.main()
