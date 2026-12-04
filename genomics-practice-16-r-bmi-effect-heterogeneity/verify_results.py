#!/usr/bin/env python3
"""Independent standard-library numerical check of every reported R contrast."""
import csv
from decimal import Decimal
import hashlib
import math
import re
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from retrieve_data import verify, HEADER
import gzip


def read(name):
    with gzip.open(ROOT / f"data/{name}_subset.tsv.gz", "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bh(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    out = [0.0] * len(values)
    previous = 1.0
    for rank in range(len(values), 0, -1):
        i = order[rank - 1]
        previous = min(previous, values[i] * len(values) / rank)
        out[i] = previous
    return out


def close(a, b):
    if not math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-12):
        raise AssertionError(f"Numerical mismatch: {a} versus {b}")


def halfunit(s):
    return .5 * 10.0 ** Decimal(s).as_tuple().exponent


def main():
    verify()
    alpha = float(re.search(r"alpha\s*=\s*([0-9.eE+-]+)", (ROOT / "config.R").read_text())[1])
    with open(ROOT / "outputs/receipt.csv") as handle:
        for row in csv.DictReader(handle):
            path = ROOT / row["file"]
            if hashlib.md5(path.read_bytes()).hexdigest() != row["md5"]:
                raise AssertionError(f"Receipt mismatch: {row['file']}")
    men = {r["SNP"]: r for r in read("men")}
    women = {r["SNP"]: r for r in read("women")}
    with open(ROOT / "outputs/effect_comparison.csv") as handle:
        results = list(csv.DictReader(handle))
    probabilities, worst = [], []
    for row in results:
        m, w = men[row["SNP"]], women[row["SNP"]]
        sign = 1 if (m["A1"], m["A2"]) == (w["A1"], w["A2"]) else -1
        bm, bw = float(m["b"]), sign * float(w["b"])
        sm, sw = float(m["se"]), float(w["se"])
        close(row["beta_men"], bm)
        close(row["beta_women_aligned"], bw)
        delta = bm - bw
        se = math.hypot(sm, sw)
        p = math.erfc(abs(delta / se) / math.sqrt(2))
        close(row["delta"], delta)
        close(row["se_delta"], se)
        close(row["p_difference"], p)
        close(row["Q"], (delta / se) ** 2)
        uncertainty = halfunit(m["b"]) + halfunit(w["b"])
        zleast = max(0, abs(delta) - uncertainty) / math.hypot(
            sm + halfunit(m["se"]), sw + halfunit(w["se"]))
        pmax = math.erfc(zleast / math.sqrt(2))
        close(row["p_rounding_max"], pmax)
        probabilities.append(p)
        worst.append(pmax)
    for row, q, qw in zip(results, bh(probabilities), bh(worst)):
        close(row["q_difference"], q)
        close(row["q_rounding_max"], qw)
    with open(ROOT / "outputs/harmonization.csv") as handle:
        ledger = list(csv.DictReader(handle))
    eligible = {r["SNP"] for r in ledger if r["status"].startswith("eligible_")}
    if eligible != {r["SNP"] for r in results} or len(ledger) != 100000:
        raise AssertionError("Audit/result coverage differs")
    with open(ROOT / "outputs/sensitivity.csv") as handle:
        for row in csv.DictReader(handle):
            rho = float(row["rho"])
            values = []
            for r in results:
                delta, sm, sw = float(r["delta"]), float(r["se_men"]), float(r["se_women"])
                values.append(math.erfc(abs(delta) / math.sqrt(
                    2 * (sm * sm + sw * sw - 2 * rho * sm * sw))))
            if sum(p < .05 for p in values) != int(row["nominal_p_lt_005"]):
                raise AssertionError("Sensitivity count mismatch")
            if sum(q < alpha for q in bh(values)) != int(row["BH_lt_alpha"]):
                raise AssertionError("Sensitivity BH count mismatch")
            high = [p for p, r in zip(values, results) if r["high_coverage"] == "TRUE"]
            if len(high) != int(row["high_coverage_variants"]) or sum(q < alpha for q in bh(high)) != int(row["high_coverage_BH_lt_alpha"]):
                raise AssertionError("High-coverage sensitivity mismatch")
    print(f"Independent Python check passed: {len(results):,} R contrasts, rounding bounds, BH, covariance scenarios, coverage and receipt.")


if __name__ == "__main__":
    main()
