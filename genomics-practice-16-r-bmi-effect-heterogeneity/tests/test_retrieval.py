"""Tests exercise pinned genuine data and failure handling; no simulated records."""
import gzip
import hashlib
import importlib.util
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("retrieval", ROOT / "retrieve_data.py")
retrieval = importlib.util.module_from_spec(spec)
spec.loader.exec_module(retrieval)


class RetrievalTests(unittest.TestCase):
    def test_bundled_sha256(self):
        retrieval.verify()

    def test_source_schema(self):
        for name in ("men", "women"):
            with gzip.open(ROOT / f"data/{name}_subset.tsv.gz", "rb") as handle:
                self.assertEqual(handle.readline(), retrieval.HEADER)

    def test_women_membership(self):
        with gzip.open(ROOT / "data/men_subset.tsv.gz", "rt") as handle:
            ids = {line.split("\t")[0] for line in handle}
        with gzip.open(ROOT / "data/women_subset.tsv.gz", "rt") as handle:
            next(handle)
            self.assertTrue(all(line.split("\t")[0] in ids for line in handle))

    def test_full_source_pin_refuses_subset(self):
        with tempfile.TemporaryDirectory() as temp:
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                retrieval.extract({"men": ROOT / "data/men_subset.tsv.gz",
                                   "women": ROOT / "data/women_subset.tsv.gz"}, temp)

    def test_streaming_digest(self):
        path = ROOT / "data/men_subset.tsv.gz"
        self.assertEqual(retrieval.digest(path), hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    unittest.main()
