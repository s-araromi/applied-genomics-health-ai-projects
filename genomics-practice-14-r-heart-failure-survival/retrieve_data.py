#!/usr/bin/env python3
"""Reconstruct the identical original CSV from the authoritative UCI archive."""
import hashlib
import io
from pathlib import Path
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parent
FILENAME = 'heart_failure_clinical_records_dataset.csv'
URL = 'https://archive.ics.uci.edu/static/public/519/heart+failure+clinical+records.zip'
ARCHIVE_HASH = 'f0739603e2f9573ffc7d509573cbf9bcb4cc889e4eea0f35a75bec68fc9163d7'
CSV_HASH = '9c73cea7468ff5d517801ec050fe9993da5912fce4b56f296f8df3b38dd75912'


def main():
    destination = ROOT / 'data' / FILENAME
    if destination.exists():
        if hashlib.sha256(destination.read_bytes()).hexdigest() != CSV_HASH:
            raise ValueError('Existing source differs; preserve it and review manually')
        print('Original CSV SHA-256 verified')
        return
    with urllib.request.urlopen(URL, timeout=90) as response:
        payload = response.read()
    if hashlib.sha256(payload).hexdigest() != ARCHIVE_HASH:
        raise ValueError('Original archive identity changed')
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        data = archive.read(FILENAME)
    if hashlib.sha256(data).hexdigest() != CSV_HASH:
        raise ValueError('CSV identity changed')
    destination.parent.mkdir(exist_ok=True)
    with destination.open('xb') as handle:
        handle.write(data)
    print('Retrieved original UCI CSV and verified SHA-256')


if __name__ == '__main__':
    main()
