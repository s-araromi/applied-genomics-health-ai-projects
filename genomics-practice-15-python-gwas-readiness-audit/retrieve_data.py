#!/usr/bin/env python3
"""Reconstruct the unchanged first 100,000 records from the pinned GIANT release."""
import argparse
import gzip
import hashlib
from pathlib import Path
import tempfile
import urllib.request

from audit import INPUT_NAME, INPUT_HASH, digest

ROOT = Path(__file__).resolve().parent
URL = 'https://giant-consortium.web.broadinstitute.org/images/1/15/SNP_gwas_mc_merge_nogc.tbl.uniq.gz'
FULL_HASH = 'ddca3b30985e3428f4762f8e8aadd385504627b9b825cff1ecdc4a5e2e358b44'


def reconstruct(full_source, target):
    if digest(full_source) != FULL_HASH:
        raise ValueError('Complete source digest changed')
    with gzip.open(full_source,'rb') as handle:
        lines = [next(handle) for _ in range(100001)]
    if target.exists():
        raise FileExistsError('Refusing to replace existing subset')
    with target.open('xb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as compressed:
            compressed.writelines(lines)
    if digest(target) != INPUT_HASH:
        raise ValueError('Reconstructed subset differs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full-source',type=Path)
    parser.add_argument('--output',type=Path,default=ROOT/'data'/INPUT_NAME)
    args = parser.parse_args()
    if args.output.exists():
        if digest(args.output) != INPUT_HASH:
            raise ValueError('Existing subset differs; preserve and review')
        print('Original subset SHA-256 verified')
        return
    args.output.parent.mkdir(parents=True,exist_ok=True)
    if args.full_source:
        reconstruct(args.full_source,args.output)
    else:
        with tempfile.TemporaryDirectory(prefix='giant-source-') as temp:
            source = Path(temp)/'original.gz'
            with urllib.request.urlopen(URL,timeout=120) as response, source.open('wb') as handle:
                while block := response.read(1024*1024):
                    handle.write(block)
            reconstruct(source,args.output)
    print('Reconstructed exact authentic source subset')


if __name__ == '__main__':
    main()
