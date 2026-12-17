#!/usr/bin/env python3
"""Retrieve a referenceable phased FTO subset from the official AWS mirror."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import urllib.request
import pysam

ROOT = Path(__file__).resolve().parent
BASE = "https://1000genomes.s3.amazonaws.com/release/20130502/"
VCF = "ALL.chr16.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
MARKERS = {"rs1421085","rs1558902","rs1121980","rs17817449","rs8050136",
           "rs3751812","rs9939609","rs7202116","rs9941349","rs9930506"}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def extract(vcf_path, target):
    """Retain original text rows and header from the released VCF."""
    with pysam.TabixFile(str(vcf_path)) as inp:
        rows = [row for row in inp.fetch("16", 53779999, 53860000)
                if row.split("\t",3)[2] in MARKERS]
        if {r.split("\t")[2] for r in rows} != MARKERS or len(rows) != len(MARKERS):
            raise ValueError("The release does not contain the exact declared marker panel")
        with open(target, "wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out:
                out.write(("\n".join(inp.header)+"\n"+"\n".join(rows)+"\n").encode())


def retrieve(source_dir=None):
    expected=json.loads((ROOT/"data/provenance.json").read_text())
    # AWS supports indexed reads; EBI FTP is not used for repeated remote ranges.
    # A local complete VCF/index is also supported, without a network VCF query.
    with tempfile.TemporaryDirectory(prefix=".retrieve-",dir=ROOT/"data") as temp:
        temp=Path(temp)
        vcf_path = Path(source_dir)/VCF if source_dir else BASE+VCF
        extract(vcf_path,temp/"fto.vcf.gz")
        if source_dir:
            shutil.copyfile(Path(source_dir)/PANEL,temp/"samples.panel")
        else:
            with urllib.request.urlopen(BASE+PANEL,timeout=60) as inp, open(temp/"samples.panel","wb") as out:
                shutil.copyfileobj(inp,out)
        for name in ["fto.vcf.gz","samples.panel"]:
            if sha(temp/name)!=expected["subset_sha256"][name]:
                raise ValueError("Source/subset hash changed; review release rather than substitute")
        for name in ["fto.vcf.gz","samples.panel"]:
            os.replace(temp/name,ROOT/"data"/name)
    print("Authentic phased subset and panel reconstructed; both SHA-256 pins match.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path,help="Complete pinned VCF, .tbi and panel directory")
    args=p.parse_args()
    retrieve(args.source_dir)
