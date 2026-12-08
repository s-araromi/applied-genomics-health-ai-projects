"""Nested validation of CKD classification and missingness shortcuts.

All transformations are fitted inside training folds. Outputs describe a
retrospective, single-source benchmark, not a clinical diagnostic system.
"""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.calibration import CalibratedClassifierCV
from sklearn.dummy import DummyClassifier
from sklearn.impute import SimpleImputer
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (roc_auc_score, average_precision_score,
    brier_score_loss, log_loss, confusion_matrix)
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from retrieve_data import SHA256, sha

FEATURES = ["age", "bp", "bgr", "bu", "sc", "sod", "pot", "hemo", "pcv", "wbcc", "rbcc"]
MODELS = ["values", "without_urea_creatinine", "missingness_only", "prevalence"]


def load_data(path):
    if sha(path) != SHA256:
        raise ValueError("Genuine source SHA-256 mismatch")
    raw = pd.read_csv(path)
    if raw.shape != (400, 25) or raw.columns[-1] != "class":
        raise ValueError("Unexpected source schema")
    labels = raw["class"].astype(str).str.replace("\\t", "", regex=False).str.strip()
    if not labels.isin(["ckd", "notckd"]).all():
        raise ValueError("Unknown or missing outcome")
    x = raw[FEATURES].apply(pd.to_numeric, errors="raise")
    if np.isinf(x.to_numpy()).any():
        raise ValueError("Infinite source measurements")
    y = (labels == "ckd").astype(int).to_numpy()
    # All 24 released predictors define duplicate groups; outcome is excluded.
    # These are record-equivalence groups, not verified patient identifiers.
    groups = pd.util.hash_pandas_object(raw.drop(columns="class").fillna("<missing>"),
                                        index=False).to_numpy()
    return raw, x, y, groups


def representation(x, name):
    if name == "missingness_only":
        return x.isna().astype(float)
    if name == "without_urea_creatinine":
        return x.drop(columns=["bu", "sc"])
    return x


def pipeline():
    return Pipeline([("impute", SimpleImputer(strategy="median", keep_empty_features=True)),
                     ("scale", StandardScaler()),
                     ("model", LogisticRegression(max_iter=3000, solver="lbfgs"))])


def splits(y, groups, n, seed):
    cv = StratifiedGroupKFold(n_splits=n, shuffle=True, random_state=seed)
    result = list(cv.split(np.zeros(len(y)), y, groups))
    for train, test in result:
        if set(groups[train]) & set(groups[test]) or len(np.unique(y[test])) != 2:
            raise ValueError("Invalid group split")
    return result


def metrics(y, p, threshold=.5):
    tn, fp, fn, tp = confusion_matrix(y, p >= threshold, labels=[0, 1]).ravel()
    return dict(n=len(y), positives=int(sum(y)),
        auc=roc_auc_score(y, p) if len(np.unique(y)) == 2 else np.nan,
        average_precision=average_precision_score(y, p) if sum(y) else np.nan,
        brier=brier_score_loss(y, p), log_loss=log_loss(y, p, labels=[0, 1]),
        sensitivity=tp/(tp+fn) if tp+fn else np.nan,
        specificity=tn/(tn+fp) if tn+fp else np.nan)


def fit_analysis(x, y, groups, cfg):
    predictions, tuning, audit, importances = [], [], [], []
    for repeat, seed in enumerate(cfg["seeds"]):
        for fold, (train, test) in enumerate(splits(y, groups, cfg["outer_folds"], seed)):
            inner = splits(y[train], groups[train], cfg["inner_folds"], seed+100+fold)
            calibration = splits(y[train], groups[train], cfg["inner_folds"], seed+200+fold)
            for stage, pairs in [("inner", inner), ("calibration", calibration)]:
                for k, (a, b) in enumerate(pairs):
                    for role, indices in [("train", a), ("validation", b)]:
                        audit.extend(dict(repeat=repeat, fold=fold, stage=stage, split=k,
                                          role=role, row_id=int(i)) for i in train[indices])
            for role, indices in [("train", train), ("test", test)]:
                audit.extend(dict(repeat=repeat, fold=fold, stage="outer", split=fold,
                                  role=role, row_id=int(i)) for i in indices)
            for name in MODELS:
                z = representation(x, name)
                if name == "prevalence":
                    fitted = DummyClassifier(strategy="prior").fit(z.iloc[train], y[train])
                    best_c = np.nan
                else:
                    search = GridSearchCV(pipeline(), {"model__C": cfg["C"]},
                        cv=inner, scoring="neg_brier_score", n_jobs=1, error_score="raise")
                    search.fit(z.iloc[train], y[train])
                    best_c = search.best_params_["model__C"]
                    fitted = CalibratedClassifierCV(clone(search.best_estimator_),
                        method="sigmoid", cv=calibration, ensemble=True, n_jobs=1)
                    fitted.fit(z.iloc[train], y[train])
                p = fitted.predict_proba(z.iloc[test])[:, 1]
                predictions.extend(dict(repeat=repeat, fold=fold, model=name, row_id=int(i),
                    y=int(y[i]), probability=float(prob), missing=int(x.iloc[i].isna().sum()))
                    for i, prob in zip(test, p))
                tuning.append(dict(repeat=repeat, fold=fold, model=name, C=best_c))
                if name == "values":
                    imp = permutation_importance(fitted, z.iloc[test], y[test],
                        scoring="neg_brier_score", n_repeats=cfg["permutations"],
                        random_state=seed+fold, n_jobs=1)
                    importances.extend(dict(repeat=repeat, fold=fold, feature=feature,
                        brier_increase=float(value)) for feature, value in
                        zip(z.columns, imp.importances_mean))
    return (pd.DataFrame(predictions), pd.DataFrame(tuning),
            pd.DataFrame(audit), pd.DataFrame(importances))


def summarize(predictions, cfg):
    fold_rows, repeat_rows, subgroup_rows = [], [], []
    for (repeat, fold, name), d in predictions.groupby(["repeat", "fold", "model"]):
        fold_rows.append(dict(repeat=repeat, fold=fold, model=name,
                              **metrics(d.y, d.probability, cfg["threshold"])))
    for (repeat, name), d in predictions.groupby(["repeat", "model"]):
        repeat_rows.append(dict(repeat=repeat, model=name,
                               **metrics(d.y, d.probability, cfg["threshold"])))
        for group, mask in [("complete_panel", d.missing == 0), ("incomplete_panel", d.missing > 0)]:
            s = d.loc[mask]
            subgroup_rows.append(dict(repeat=repeat, model=name, group=group,
                                     **metrics(s.y, s.probability, cfg["threshold"])))
    return pd.DataFrame(fold_rows), pd.DataFrame(repeat_rows), pd.DataFrame(subgroup_rows)


def conditional_bootstrap(predictions, cfg):
    # Resample original source rows jointly across models and repeats.
    # These are empirical uncertainty resamples, not new or simulated patients.
    pivot = predictions.pivot(index="row_id", columns=["repeat", "model"], values="probability")
    y = predictions.groupby("row_id").y.first().loc[pivot.index].to_numpy()
    rng = np.random.default_rng(cfg["seeds"][0]+900)
    rows = []
    for comparator in ["missingness_only", "without_urea_creatinine", "prevalence"]:
        deltas = []
        for _ in range(cfg["bootstrap"]):
            # Outcome-stratified paired resampling conditions on the observed case mix.
            indices = np.concatenate([rng.choice(np.where(y == cls)[0], sum(y == cls), replace=True)
                                      for cls in [0, 1]])
            ds = []
            for repeat in range(len(cfg["seeds"])):
                a = pivot[(repeat, "values")].to_numpy()[indices]
                b = pivot[(repeat, comparator)].to_numpy()[indices]
                ds.append(np.mean((a-y[indices])**2-(b-y[indices])**2))
            deltas.append(np.mean(ds))
        point = np.mean([np.mean((pivot[(r,"values")].to_numpy()-y)**2 -
                                 (pivot[(r,comparator)].to_numpy()-y)**2)
                         for r in range(len(cfg["seeds"]))])
        lo, hi = np.quantile(deltas, [.025, .975])
        rows.append(dict(comparator=comparator, brier_difference=float(point),
                         conditional_low=float(lo), conditional_high=float(hi)))
    return pd.DataFrame(rows)
