"""Test bounded response handling and redaction using a local curl substitute."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

SCRIPT = (Path(__file__).resolve().parents[1] / "scripts/external_metadata"
          / "20_probe_xatlas_download_routes.py")
spec = importlib.util.spec_from_file_location("xatlas_route_probe", SCRIPT)
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)

FAKE_CURL = '''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
args = sys.argv[1:]
assert args[args.index("--max-time") + 1] == "45"
assert args[args.index("--proto") + 1] == "=https"
assert args[args.index("--proto-redir") + 1] == "=https"
Path(os.environ["PROBE_FIXTURE_CALL"]).write_text(json.dumps(args))
Path(args[args.index("--dump-header") + 1]).write_text(os.environ["PROBE_FIXTURE_HEADERS"])
sys.stdout.buffer.write(Path(os.environ["PROBE_FIXTURE_BODY"]).read_bytes())
sys.stdout.buffer.flush()
print("\\nVC_PROBE_META:" + os.environ["PROBE_FIXTURE_META"], file=sys.stderr, flush=True)
sys.exit(int(os.environ.get("PROBE_FIXTURE_EXIT", "0")))
'''


class ProbeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="vc-route-tests-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.body = self.root / "body"
        self.body.write_bytes(b"abcdefgh")
        binary = self.root / "bin"
        binary.mkdir()
        curl = binary / "curl"
        curl.write_text(FAKE_CURL)
        curl.chmod(0o755)
        self.original = self.root / "HCT116_filtered_dual_guide_cells.h5ad.partial"
        self.original.write_bytes(b"keep existing count prefix")
        meta = {"http_code": 206, "time_total": 1, "speed_download": 8,
                "url_effective": "https://s3.example/file?X-Amz-Signature=SECRET"}
        self.env = dict(PATH=str(binary) + os.pathsep + os.environ["PATH"],
                        PROBE_FIXTURE_BODY=str(self.body),
                        PROBE_FIXTURE_CALL=str(self.root / "call"),
                        PROBE_FIXTURE_HEADERS=(
                            "HTTP/1.1 302 Found\nLocation: https://s3.example/file?token=SECRET\n\n"
                            "HTTP/1.1 206 Partial Content\nContent-Range: bytes 10-17/100\n\n"),
                        PROBE_FIXTURE_META=json.dumps(meta))

    def run_probe(self, count=8, total=100, **kwargs):
        with patch.dict(os.environ, self.env):
            result = probe.probe("https://api.example/file", 10, count, total, **kwargs)
        self.assertEqual(self.original.read_bytes(), b"keep existing count prefix")
        self.assertNotIn("SECRET", json.dumps(result))
        return result

    def test_complete_exact_range_and_redacted_redirect(self):
        result = self.run_probe(fresh=True)
        self.assertTrue(result["sample_complete"])
        self.assertTrue(result["range_valid"])
        self.assertEqual(result["final_host"], "s3.example")
        self.assertEqual(result["prefix_sha256"], hashlib.sha256(b"abcdefgh").hexdigest())
        args = json.loads((self.root / "call").read_text())
        self.assertIn("Cache-Control: no-cache", args)

    def test_ignored_range_is_bounded(self):
        self.body.write_bytes(b"x" * (2 * 1024 * 1024))
        self.env["PROBE_FIXTURE_HEADERS"] = "HTTP/1.1 200 OK\n\n"
        result = self.run_probe()
        self.assertTrue(result["body_limit_exceeded"])
        self.assertEqual(result["body_bytes"], 9)
        self.assertFalse(result["sample_complete"])

    def test_short_timeout_is_recorded_without_acceptance(self):
        self.body.write_bytes(b"abc")
        self.env["PROBE_FIXTURE_EXIT"] = "28"
        result = self.run_probe()
        self.assertEqual(result["curl_exit"], 28)
        self.assertEqual(result["body_bytes"], 3)
        self.assertFalse(result["sample_complete"])

    def test_403_error_code_is_retained(self):
        self.body.write_bytes(b"<Error><Code>ExpiredToken</Code><Message>Token expired</Message></Error>")
        self.env["PROBE_FIXTURE_HEADERS"] = "HTTP/1.1 403 Forbidden\n\n"
        self.env["PROBE_FIXTURE_META"] = json.dumps({"http_code": 403})
        self.env["PROBE_FIXTURE_EXIT"] = "22"
        result = self.run_probe(count=1024)
        self.assertEqual(result["error_code"], "ExpiredToken")
        self.assertEqual(result["error_message"], "Token expired")
        self.assertFalse(result["sample_complete"])

    def test_wrong_range_is_not_accepted(self):
        self.env["PROBE_FIXTURE_HEADERS"] = "HTTP/1.1 206 Partial Content\nContent-Range: bytes 0-7/100\n\n"
        result = self.run_probe()
        self.assertFalse(result["range_valid"])
        self.assertFalse(result["sample_complete"])

    def test_small_whole_file_control_is_hashed(self):
        self.env["PROBE_FIXTURE_HEADERS"] = "HTTP/1.1 200 OK\n\n"
        self.env["PROBE_FIXTURE_META"] = json.dumps({"http_code": 200})
        with patch.object(probe, "CONTROL_SHA256", hashlib.sha256(b"abcdefgh").hexdigest()):
            result = self.run_probe(total=8, whole=True)
        self.assertTrue(result["control_sha256_matches_pin"])
        args = json.loads((self.root / "call").read_text())
        self.assertNotIn("--range", args)


if __name__ == "__main__":
    unittest.main()
