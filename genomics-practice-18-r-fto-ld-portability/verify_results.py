#!/usr/bin/env python3
"""Independent standard-library verification of haplotype LD and R receipts."""
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def close(a,b):
    if not math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12):
        raise ValueError(f"Numerical disagreement: {a} versus {b}")


def verify():
    manifest=json.loads((ROOT/"data/provenance.json").read_text())
    for name,digest in manifest["subset_sha256"].items():
        if hashlib.sha256((ROOT/"data"/name).read_bytes()).hexdigest()!=digest:
            raise ValueError("Pinned source subset changed")
    for row in rows(ROOT/"outputs/receipt.csv"):
        if hashlib.md5((ROOT/row["file"]).read_bytes()).hexdigest()!=row["md5"]:
            raise ValueError("Workflow receipt mismatch: "+row["file"])
    with gzip.open(ROOT/"data/fto.vcf.gz","rt") as f:
        lines=[l.strip().split("\t") for l in f if not l.startswith("##")]
    names=lines[0][9:]
    genotypes={r[2]:[tuple(map(int,g.split("|"))) for g in r[9:]] for r in lines[1:]}
    with open(ROOT/"data/samples.panel") as f:
        panel={r["sample"]:r for r in csv.DictReader(f,delimiter="\t")}
    count=0
    for r in rows(ROOT/"outputs/pairwise_ld.csv"):
        indices=[i for i,s in enumerate(names) if r["level"]=="pooled" or panel[s][r["level"]]==r["group"]]
        counts=[0]*4
        for i in indices:
            for h in [0,1]:
                counts[2*genotypes[r["marker_a"]][i][h]+genotypes[r["marker_b"]][i][h]]+=1
        for name,v in zip(["hap00","hap01","hap10","hap11"],counts):
            close(r[name],v)
        n=sum(counts)
        pa=(counts[2]+counts[3])/n;pb=(counts[1]+counts[3])/n
        d=counts[3]/n-pa*pb
        denominator=pa*(1-pa)*pb*(1-pb)
        dmax=min(pa*(1-pb),(1-pa)*pb) if d>=0 else min(pa*pb,(1-pa)*(1-pb))
        for name,value in [("p_alt_a",pa),("p_alt_b",pb),("D",d),("r2",d*d/denominator),("Dprime",d/dmax)]:
            close(r[name],value)
        count+=1
    for r in rows(ROOT/"outputs/mixture_decomposition.csv"):
        close(r["D_pooled"],float(r["D_within"])+float(r["D_between"]))
    for r in rows(ROOT/"outputs/anchor_intervals.csv"):
        if not (0<=float(r["r2_low"])<=float(r["r2_high"])<=1+1e-12):
            raise ValueError("Bootstrap interval bounds invalid")
        if int(r["finite_replicates"])<450:
            raise ValueError("Too many non-estimable bootstrap replicates")
    print(f"Independent check passed: {count} pair/group LD estimates, haplotype counts, mixture identities and receipt hashes.")


if __name__=="__main__":
    verify()
