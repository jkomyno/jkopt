"""Exercise the pinned MPS cache with offline archives."""

import bz2
import gzip
import tempfile
import unittest
from pathlib import Path

from fetch_benchmarks import sha256
from fetch_stress import fetch


class StressCacheTest(unittest.TestCase):
    def test_repair_corrupt_file_and_reuse_good_cache_offline(self):
        for codec, encode in [("gzip", gzip.compress), ("bzip2", bz2.compress)]:
            with self.subTest(codec=codec), tempfile.TemporaryDirectory() as tmp:
                cache = Path(tmp)
                work = cache / "work"
                work.mkdir()
                model = b"NAME TEST\nENDATA\n"
                archive = cache / "archive"
                archive.write_bytes(encode(model))
                row = {
                    "name": "test",
                    "format": codec,
                    "url": archive.as_uri(),
                    "sha256": sha256(archive.read_bytes()),
                    "mps_sha256": sha256(model),
                }

                target = cache / "test.mps"
                target.write_bytes(b"partial")
                for pin in ["sha256", "mps_sha256"]:
                    with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                        fetch({**row, pin: "0" * 64}, cache, work)
                    self.assertEqual(target.read_bytes(), b"partial")

                self.assertEqual(fetch(row, cache, work).read_bytes(), model)
                archive.unlink()
                self.assertEqual(fetch(row, cache, work).read_bytes(), model)
