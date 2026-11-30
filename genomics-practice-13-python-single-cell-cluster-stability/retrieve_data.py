#!/usr/bin/env python3
"""Retrieve the original versioned 10x archive, enforcing its pinned identity."""
import hashlib
import os
from pathlib import Path
import tempfile
import urllib.request
from single_cell import ARCHIVE, SOURCE_URL, SOURCE_SHA256


def main():
    destination = Path(__file__).resolve().parent / 'data' / ARCHIVE
    destination.parent.mkdir(exist_ok=True)
    if destination.exists():
        if hashlib.sha256(destination.read_bytes()).hexdigest() != SOURCE_SHA256:
            raise ValueError('Existing archive identity differs; preserve it and review manually')
        print('Existing original archive verified')
        return
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as handle:
            temporary = Path(handle.name)
            with urllib.request.urlopen(SOURCE_URL, timeout=120) as response:
                while block := response.read(1024 * 1024):
                    handle.write(block)
        if hashlib.sha256(temporary.read_bytes()).hexdigest() != SOURCE_SHA256:
            raise ValueError('Downloaded archive identity differs')
        os.replace(temporary, destination)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    print('Downloaded and verified original 10x archive')


if __name__ == '__main__':
    main()
