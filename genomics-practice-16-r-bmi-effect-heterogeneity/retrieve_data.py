#!/usr/bin/env python3
"""Reconstruct a pinned, unchanged GIANT subset using Python standard library."""
import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import urllib.request

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "men": ("https://giant-consortium.web.broadinstitute.org/images/7/7b/Men_SNP_gwas_mc_merge_nogc.tbl.uniq.gz",
            "e216663a5429b46e05a6ef7030d5b87f299e97cc27fcd5c21f33226cf3a716f9"),
    "women": ("https://giant-consortium.web.broadinstitute.org/images/0/0d/Women_SNP_gwas_mc_merge_nogc.tbl.uniq.gz",
              "8a580b694f26f376d7067eac8d213f4f9bc705d29bc07be41c6edac435ecd3fd"),
}
HEADER = b"SNP\tA1\tA2\tFreq1.Hapmap\tb\tse\tp\tN\n"
LIMIT = 100_000


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def extract(sources, target):
    """Keep first men's rows; scan all women's rows for every matching SNP ID."""
    target = Path(target)
    target.mkdir(parents=True, exist_ok=True)
    selected = set()
    statistics = {}
    for stratum in ("men", "women"):
        source = Path(sources[stratum])
        if digest(source) != SOURCES[stratum][1]:
            raise ValueError(f"Pinned full-source SHA-256 mismatch: {stratum}")
        destination = target / f"{stratum}_subset.tsv.gz"
        rows = retained = 0
        max_n = 0.0
        # Empty filename and fixed mtime give reproducible gzip bytes.
        with gzip.open(source, "rb") as inp, open(destination, "wb") as raw:
            if inp.readline() != HEADER:
                raise ValueError(f"Unexpected source schema: {stratum}")
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
                out.write(HEADER)
                for rows, line in enumerate(inp, start=1):
                    fields = line.rstrip(b"\r\n").split(b"\t")
                    if len(fields) != 8:
                        raise ValueError(f"Malformed row {rows}: {stratum}")
                    n = float(fields[7])
                    if math.isfinite(n):
                        max_n = max(max_n, n)
                    keep = rows <= LIMIT if stratum == "men" else fields[0] in selected
                    if keep:
                        selected.add(fields[0]) if stratum == "men" else None
                        out.write(line)
                        retained += 1
        if stratum == "men" and retained != LIMIT:
            raise ValueError("Insufficient source rows")
        statistics[stratum] = dict(full_rows=rows, retained_rows=retained, full_max_N=max_n,
                                  source_url=SOURCES[stratum][0], source_sha256=SOURCES[stratum][1],
                                  subset_sha256=digest(destination),
                                  subset_md5=digest(destination, "md5"))
    return statistics


def verify():
    manifest = json.loads((ROOT / "data/source_manifest.json").read_text())
    for stratum in SOURCES:
        path = ROOT / f"data/{stratum}_subset.tsv.gz"
        if digest(path) != manifest["strata"][stratum]["subset_sha256"]:
            raise ValueError(f"Bundled subset changed: {stratum}")
    print("Both bundled subset SHA-256 values verified.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true", help="Verify bundled subsets without network access")
    p.add_argument("--source-dir", type=Path, help="Use predownloaded men.gz and women.gz")
    args = p.parse_args()
    if args.verify:
        verify()
        return
    expected = json.loads((ROOT / "data/source_manifest.json").read_text())["strata"]
    # Reconstruction is staged; unexpected source or subset bytes never replace bundled data.
    # Stage beside the destination so atomic replacements also work when /tmp
    # and the checkout live on different mounted filesystems.
    with tempfile.TemporaryDirectory(prefix=".retrieve-", dir=ROOT / "data") as temp:
        temp = Path(temp)
        paths = {}
        for stratum, (url, _) in SOURCES.items():
            paths[stratum] = temp / f"{stratum}.gz"
            if args.source_dir:
                shutil.copyfile(args.source_dir / f"{stratum}.gz", paths[stratum])
            else:
                with urllib.request.urlopen(url, timeout=120) as response, open(paths[stratum], "wb") as out:
                    shutil.copyfileobj(response, out)
        actual = extract(paths, temp / "subset")
        if actual != expected:
            raise ValueError("Source/subset manifest changed; review the release before updating it")
        for stratum in SOURCES:
            os.replace(temp / "subset" / f"{stratum}_subset.tsv.gz",
                       ROOT / "data" / f"{stratum}_subset.tsv.gz")
    verify()


if __name__ == "__main__":
    main()
