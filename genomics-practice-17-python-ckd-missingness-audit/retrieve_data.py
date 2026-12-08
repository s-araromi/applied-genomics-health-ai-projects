#!/usr/bin/env python3
"""Retrieve the exact public UCI release; never substitute another dataset."""
import hashlib
from pathlib import Path
import tempfile
import urllib.request
import os

ROOT = Path(__file__).resolve().parent
URL = "https://archive.ics.uci.edu/static/public/336/data.csv"
SHA256 = "0eeea8d17f5ad8792d854999d6ddf1602ec4e116616f6ccdfdaef0ba8109e694"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def retrieve():
    destination = ROOT / "data/uci336.csv"
    destination.parent.mkdir(exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as handle:
        stage = Path(handle.name)
        try:
            with urllib.request.urlopen(URL, timeout=60) as response:
                handle.write(response.read())
            handle.close()
            if sha(stage) != SHA256:
                raise ValueError("Source bytes changed; review the release before updating the pin")
            os.replace(stage, destination)
        finally:
            stage.unlink(missing_ok=True)
    print("Pinned UCI 336 source verified.")


if __name__ == "__main__":
    retrieve()
