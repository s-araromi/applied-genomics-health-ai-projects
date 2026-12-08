#!/usr/bin/env python3
"""Recompute output accounting and probability metrics without sklearn metrics."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from retrieve_data import sha, SHA256
ROOT = Path(__file__).resolve().parent


def verify():
    if sha(ROOT/"data/uci336.csv") != SHA256:
        raise ValueError("Source integrity failed")
    receipt=json.loads((ROOT/"outputs/receipt.json").read_text())
    for p,h in receipt["identity"]["inputs"].items():
        if sha(ROOT/p) != h:
            raise ValueError("Input/code receipt differs: "+p)
    for p,h in receipt["outputs"].items():
        if sha(ROOT/"outputs"/p) != h:
            raise ValueError("Output receipt differs: "+p)
    p=pd.read_csv(ROOT/"outputs/predictions.csv")
    if len(p)!=3200 or p.groupby(["repeat","model"]).row_id.nunique().ne(400).any():
        raise ValueError("Held-out coverage differs from the default two-repeat design")
    r=pd.read_csv(ROOT/"outputs/repeat_metrics.csv")
    for _,row in r.iterrows():
        d=p[(p.repeat==row["repeat"]) & (p.model==row.model)]
        y=d.y.to_numpy(); probability=d.probability.to_numpy()
        n1=sum(y); n0=sum(y==0)
        auc=(pd.Series(probability).rank(method="average").to_numpy()[y==1].sum() -
             n1*(n1+1)/2)/(n1*n0)
        brier=np.mean((probability-y)**2)
        loss=-np.mean(y*np.log(np.clip(probability,1e-15,1-1e-15))+
                         (1-y)*np.log(np.clip(1-probability,1e-15,1-1e-15)))
        for metric,value in [("auc",auc),("brier",brier),("log_loss",loss)]:
            if not np.isclose(value,row[metric],rtol=1e-8,atol=1e-10):
                raise ValueError("Independent metric mismatch: "+metric)
    audit=pd.read_csv(ROOT/"outputs/split_audit.csv")
    for (repeat,fold),d in audit.groupby(["repeat","fold"]):
        outer=d[d.stage=="outer"]
        train=set(outer[outer.role=="train"].row_id); test=set(outer[outer.role=="test"].row_id)
        if train & test or train | test != set(range(400)):
            raise ValueError("Outer membership error")
        for stage in ["inner","calibration"]:
            inner=d[d.stage==stage]
            for _,s in inner.groupby("split"):
                a=set(s[s.role=="train"].row_id); b=set(s[s.role=="validation"].row_id)
                if a & b or a | b != train or (a|b)&test:
                    raise ValueError("Nested split leakage")
    print("Independent verification passed: 3,200 predictions, 8 repeat-level metrics, nested membership and all receipt hashes.")


if __name__=="__main__":
    verify()
