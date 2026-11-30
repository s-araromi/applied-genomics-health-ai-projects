#!/usr/bin/env python3
"""Download and verify the pinned MIT-BIH source files for Project 12."""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path
import time
import urllib.request


ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "data" / "source_manifest.csv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def valid(path: Path, expected_size: int, expected_hash: str) -> bool:
    return path.is_file() and path.stat().st_size == expected_size and sha256(path) == expected_hash


def download(url: str, destination: Path, attempts: int = 4) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "project-12-reproducible-retrieval/1.0"})
    error: Exception | None = None
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(request, timeout=90) as response, destination.open("wb") as output:
                while True:
                    block = response.read(1024 * 1024)
                    if not block:
                        break
                    output.write(block)
            return
        except Exception as exc:  # network failures are reported after bounded retries
            error = exc
            if destination.exists():
                destination.unlink()
            time.sleep(2 ** attempt)
    raise RuntimeError(f"download failed after {attempts} attempts: {url}") from error


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, default=ROOT / "data" / "raw")
    parser.add_argument("--replace-invalid", action="store_true",
                        help="replace an existing file only when its pinned identity is wrong")
    args = parser.parse_args()
    destination = args.destination.expanduser().resolve()
    destination.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(MANIFEST.open(newline="", encoding="utf-8")))
    if len(rows) != 132:
        raise ValueError("source manifest must contain 132 files")
    downloaded = reused = 0
    for row in rows:
        target = destination / row["file"]
        expected_size = int(row["size_bytes"])
        expected_hash = row["sha256"]
        if valid(target, expected_size, expected_hash):
            reused += 1
            continue
        if target.exists() and not args.replace_invalid:
            raise ValueError(f"existing file has the wrong identity: {target}")
        temporary = destination / f".{target.name}.part-{os.getpid()}"
        download(row["url"], temporary)
        if not valid(temporary, expected_size, expected_hash):
            temporary.unlink(missing_ok=True)
            raise ValueError(f"downloaded file failed identity verification: {row['file']}")
        os.replace(temporary, target)
        downloaded += 1
        print(f"verified {row['file']}")
    print(f"Verified {len(rows)} pinned files: {downloaded} downloaded, {reused} reused.")


if __name__ == "__main__":
    main()
