"""Offline checks for the large SOCP manifest, downloads and streaming conversion."""

import gzip
import hashlib
import io
import struct
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import cbf
import compare_cblib as compare
import large_socp


class LargeSocpTests(unittest.TestCase):
    def test_pinned_selection(self):
        models = large_socp.selection(None)
        self.assertEqual(large_socp.selection(["dsNRL"]), large_socp.selection(["2013_dsNRL"]))
        with self.assertRaisesRegex(ValueError, "unknown instances"):
            large_socp.selection(["chainsing-1000-1"])
        names = {model["asu"] for model in models}
        self.assertEqual(len(models), 18)
        self.assertEqual(names, set("""
            beam7 beam30 chainsing-50000-1 chainsing-50000-2 chainsing-50000-3
            db-joint-soerensen db-plate-yield-line dsNRL firL1 firL1Linfalph firL1Linfeps
            firL2L1alph firL2L1eps firL2Linfalph firL2Linfeps firL2a firLinf wbNRL
        """.split()))
        for model in models:
            self.assertEqual(model["name"].removeprefix("2013_"), model["asu"])
            self.assertGreater(int(model["bytes"]), 8)
            self.assertGreater(int(model["isize"]), 0)
            self.assertRegex(model["crc32"], "^[0-9a-f]{8}$")
            if model["sha256"]:
                self.assertRegex(model["sha256"], "^[0-9a-f]{64}$")

    def test_resume_and_reject_wrong_checksum(self):
        archive = gzip.compress(b"test data")
        crc, isize = struct.unpack("<II", archive[-8:])
        n = len(archive)
        case = dict(bytes=str(n), crc32=f"{crc:08x}", isize=str(isize),
                    sha256=hashlib.sha256(archive).hexdigest())
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "model.cbf.gz"
            response = io.BytesIO(archive[:5])
            response.status = 200
            response.headers = {"Content-Length": str(n)}
            with patch("urllib.request.urlopen", return_value=response):
                with self.assertRaisesRegex(EOFError, "resume"):
                    large_socp.fetch(path, case, "https://example.org/model.cbf.gz", None)
            self.assertFalse(path.exists())
            response = io.BytesIO(archive[5:])
            response.status = 206
            response.headers = {"Content-Range": f"bytes 5-{n - 1}/{n}", "Content-Length": str(n - 5)}
            with patch("urllib.request.urlopen", return_value=response) as urlopen:
                large_socp.fetch(path, case, "https://example.org/model.cbf.gz", None)
                self.assertEqual(urlopen.call_args.args[0].get_header("Range"), "bytes=5-")
            self.assertEqual(path.read_bytes(), archive)
            with self.assertRaisesRegex(ValueError, "checksum"):
                large_socp.validate(path, dict(case, sha256="0" * 64))
            with self.assertRaisesRegex(ValueError, "gzip footer"):
                large_socp.validate(path, dict(case, sha256="", isize="1"))
            damaged = bytearray(archive)
            damaged[12] ^= 1
            path.write_bytes(damaged)
            with self.assertRaisesRegex(ValueError, "gzip payload"):
                large_socp.fetch(path, dict(case, sha256=""), "https://example.org/model.cbf.gz", None)

    def test_streamed_model_matches_cbf_and_harness(self):
        text = """VER
1
OBJSENSE
MAX
VAR
3 1
QR 3
CON
2 1
L= 2
OBJACOORD
1
1 1.5
ACOORD
4
1 2 1
0 1 1e-14
# repeated coordinate
0 1 0.1
0 0 0
BCOORD
1
0 3
"""
        old = compare.model(cbf.read(text))
        new = compare.large_model(io.StringIO(text))
        np.testing.assert_array_equal(new.a.toarray(), old.a.toarray())
        output = io.StringIO()
        compare.jkopt_input(new, output=output)
        self.assertEqual(output.getvalue(), compare.jkopt_input(old)[0])
        with self.assertRaises(cbf.Unsupported):
            compare.large_model(io.StringIO(text + "INT\n1\n0\n"))
        with self.assertRaises(ValueError):
            compare.large_model(io.StringIO(text + "ACOORD\n1\n2 1 1\n"))


if __name__ == "__main__":
    unittest.main()
