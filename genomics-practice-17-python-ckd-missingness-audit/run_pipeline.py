#!/usr/bin/env python3
"""Offline project workflow with a read-only plan and verified output reuse."""
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.calibration import calibration_curve
from sklearn.metrics import roc_curve
from analysis import (FEATURES, load_data, fit_analysis, summarize, conditional_bootstrap)
from retrieve_data import sha

ROOT = Path(__file__).resolve().parent
PACKAGES = ["numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "joblib", "threadpoolctl"]
INPUTS = ["analysis.py", "run_pipeline.py", "retrieve_data.py", "config.json",
          "requirements.txt", "data/uci336.csv", "data/uci_metadata.json", "data/provenance.json"]


def identity():
    return dict(inputs={p: sha(ROOT/p) for p in INPUTS},
                python=platform.python_version(),
                packages={p: importlib.metadata.version(p) for p in PACKAGES})


def check_receipt():
    out = ROOT/"outputs"
    receipt = out/"receipt.json"
    if not receipt.exists():
        return False
    r = json.loads(receipt.read_text())
    actual = {p.name: sha(p) for p in out.iterdir() if p.is_file() and p.name != "receipt.json"}
    return r["identity"] == identity() and r["outputs"] == actual


def plot_outputs(x, y, p, importance, destination):
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    missing = pd.DataFrame({"CKD": x[y == 1].isna().mean(),
                            "non-CKD": x[y == 0].isna().mean()})
    missing.plot.bar(ax=axes[0,0], color=["#127587", "#c47635"])
    axes[0,0].set(title="A. Released measurement missingness", ylabel="Fraction missing")
    colors = ["#127587", "#c47635", "#7d528f", "#777777"]
    for name, color in zip(sorted(p.model.unique()), colors):
        d = p[(p.repeat == 0) & (p.model == name)]
        fpr, tpr, _ = roc_curve(d.y, d.probability)
        axes[0,1].plot(fpr, tpr, label=name.replace("_", " "), color=color)
        observed, predicted = calibration_curve(d.y, d.probability, n_bins=5, strategy="uniform")
        axes[1,0].plot(predicted, observed, "o-", label=name.replace("_"," "), color=color)
    axes[0,1].plot([0,1],[0,1],"--", color="grey", linewidth=1)
    axes[0,1].set(title="B. Held-out ROC, repeat 1", xlabel="False-positive rate", ylabel="Sensitivity")
    axes[0,1].legend(fontsize=8, loc="lower right")
    axes[1,0].plot([0,1],[0,1],"--", color="grey", linewidth=1)
    axes[1,0].set(title="C. Held-out reliability, repeat 1", xlabel="Mean predicted probability",
                  ylabel="Observed CKD fraction", xlim=(0,1), ylim=(0,1))
    imp = importance.groupby("feature").brier_increase.mean().sort_values()
    axes[1,1].barh(imp.index, imp, color="#127587")
    axes[1,1].axvline(0,color="grey",linewidth=1)
    axes[1,1].set(title="D. Held-out permutation importance", xlabel="Mean Brier increase after permutation")
    fig.suptitle("Project 17 | Retrospective CKD benchmark and missingness audit", fontsize=14)
    fig.savefig(destination, dpi=160, metadata={"Software":"Project 17"})
    plt.close(fig)


def run(force=False, dry=False):
    cfg = json.loads((ROOT/"config.json").read_text())
    if (len(set(cfg["seeds"])) != len(cfg["seeds"]) or not cfg["seeds"] or
        cfg["outer_folds"] < 2 or cfg["inner_folds"] < 2 or
        not cfg["C"] or min(cfg["C"]) <= 0 or
        not 0 < cfg["threshold"] < 1 or cfg["bootstrap"] < 100 or cfg["permutations"] < 1):
        raise ValueError("Invalid workflow configuration")
    raw, x, y, groups = load_data(ROOT/"data/uci336.csv")
    print("Plan: verify source -> grouped nested validation -> missingness/ablation audit -> report -> receipt")
    if dry:
        print("Read-only plan validated; no files written.")
        return
    out = ROOT/"outputs"
    if not force and check_receipt():
        print("Verified cached output integrity and runtime identity.")
        return
    if out.exists() and any(out.iterdir()) and not force:
        raise ValueError("Stale or unverified outputs; inspect then regenerate with --force")
    p, tuning, audit, importance = fit_analysis(x, y, groups, cfg)
    folds, repeats, subgroups = summarize(p, cfg)
    intervals = conditional_bootstrap(p, cfg)
    if p.groupby(["repeat","model","row_id"]).size().ne(1).any():
        raise ValueError("Held-out prediction coverage invalid")
    quality = pd.DataFrame([dict(feature=f, missing=int(x[f].isna().sum()),
        minimum=float(x[f].min()), maximum=float(x[f].max()),
        CKD_missing=float(x.loc[y==1,f].isna().mean()),
        nonCKD_missing=float(x.loc[y==0,f].isna().mean())) for f in FEATURES])
    quality_summary = dict(rows=len(raw), CKD=int(sum(y)), nonCKD=int(sum(y==0)),
        corrected_outcome_strings=int((raw["class"] != raw["class"].str.replace("\\t","",regex=False).str.strip()).sum()),
        duplicate_predictor_rows=int(len(raw)-len(np.unique(groups))),
        complete_panel=int((x.isna().sum(axis=1)==0).sum()),
        incomplete_panel=int((x.isna().sum(axis=1)>0).sum()),
        age_min=float(x.age.min()), age_max=float(x.age.max()))
    with tempfile.TemporaryDirectory(prefix=".stage-", dir=ROOT) as temporary:
        stage = Path(temporary)
        for name, data in [("predictions",p),("tuning",tuning),("split_audit",audit),
            ("permutation_importance",importance),("fold_metrics",folds),
            ("repeat_metrics",repeats),("subgroup_metrics",subgroups),
            ("conditional_intervals",intervals),("data_quality",quality)]:
            data.to_csv(stage/(name+".csv"),index=False,float_format="%.12g")
        (stage/"quality_summary.json").write_text(json.dumps(quality_summary,indent=2)+"\n")
        (stage/"environment.json").write_text(json.dumps(identity(),indent=2)+"\n")
        plot_outputs(x,y,p,importance,stage/"audit.png")
        mean = repeats.groupby("model")[["auc","brier","sensitivity","specificity"]].mean()
        table = "\n".join(f"| {name} | {row.auc:.3f} | {row.brier:.3f} | {row.sensitivity:.3f} | {row.specificity:.3f} |"
                           for name,row in mean.iterrows())
        (stage/"STAKEHOLDER_REPORT.md").write_text(
            "# Project 17 stakeholder report\n\nExecuted comparison: 400 genuine UCI records; ten outer validation folds across two repeats.\n\n"
            "| Model | Mean repeat AUROC | Brier | Sensitivity | Specificity |\n| --- | ---: | ---: | ---: | ---: |\n"+table+
            "\n\nThe missingness-only comparator tests whether collection patterns encode the released label. "
            "A strong result is a warning about transportability, not evidence that missing tests diagnose CKD. "
            "Laboratory markers may overlap the undisclosed diagnostic process.\n\n"
            "Decision: research benchmark only. No deployment, screening recommendation or clinical prediction service. "
            "Independent, temporally documented cohorts and a verified diagnostic reference are required.\n")
        hashes = {f.name:sha(f) for f in stage.iterdir() if f.is_file()}
        out.mkdir(exist_ok=True)
        (out/"receipt.json").unlink(missing_ok=True)
        for old in out.iterdir():
            if old.is_file():
                old.unlink()
        for f in stage.iterdir():
            os.replace(f,out/f.name)
        (out/"receipt.json").write_text(json.dumps(dict(identity=identity(),outputs=hashes),indent=2)+"\n")
    print(repeats.to_string(index=False))
    print("Execution completed; run tests and verify_results.py for independent output checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    run(args.force,args.dry_run)
