#!/usr/bin/env python3
"""Read-only current RefSNP status check; no coordinates or genotypes are replaced."""
import json
from pathlib import Path
import time
import urllib.request

ROOT = Path(__file__).resolve().parent


def verify():
    provenance = json.loads((ROOT/"data/provenance.json").read_text())
    for marker in provenance["markers"]:
        url = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"+marker[2:]
        with urllib.request.urlopen(url, timeout=60) as response:
            record = json.load(response)
        if (str(record.get("refsnp_id")) != marker[2:] or
            "primary_snapshot_data" not in record or
            "withdrawn_snapshot_data" in record or "merged_snapshot_data" in record):
            raise ValueError("Reference status requires review: "+marker)
        print(marker, "active primary RefSNP")
        time.sleep(.4)
    print("All ten live records are active; historical GRCh37 source data were unchanged.")


if __name__ == "__main__":
    verify()
