import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import check_bundle as cb


class CheckBundleTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.manifest = self.root / cb.MANIFEST
        self.metadata = self.root / "bundle.json"
        for name in cb.REQUIRED - {"bundle.json"}:
            (self.root / name).write_bytes(b"{}")
        self.seal()

    def seal(self, rebuild=True):
        files = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                 for p in self.root.iterdir() if p.name not in (cb.MANIFEST, "bundle.json")}
        if rebuild:
            self.metadata.write_bytes(json.dumps({"files":files}).encode())
        files["bundle.json"] = hashlib.sha256(self.metadata.read_bytes()).hexdigest()
        self.manifest.write_bytes("".join(f"{v}  {k}\n" for k,v in files.items()).encode())

    def test_plain_html_and_stale(self):
        self.assertEqual(cb.verify(self.root)["count"], 4)
        (self.root / "report.html").write_bytes(b"ok")
        with self.assertRaisesRegex(ValueError, "extra"):
            cb.verify(self.root)
        self.seal()
        self.assertEqual(cb.verify(self.root)["count"], 5)

    def test_replacement(self):
        pin = cb.verify(self.root)["manifest_sha256"]
        self.assertTrue(cb.verify(self.root, pin)["pinned"])
        (self.root / "report.md").write_bytes(b"x" * 1200000)
        with self.assertRaisesRegex(ValueError, "digest mismatch"):
            cb.verify(self.root)
        self.seal()
        self.assertTrue(cb.verify(self.root)["ok"])
        with self.assertRaisesRegex(ValueError, "fingerprint"):
            cb.verify(self.root, pin)

    def test_metadata_inconsistent(self):
        self.metadata.write_bytes(b'{"files":{}}')
        self.seal(False)
        with self.assertRaisesRegex(ValueError, "disagrees"):
            cb.verify(self.root)

    def test_duplicate_json_key(self):
        self.metadata.write_bytes(b'{"files":{},"files":{}}')
        self.seal(False)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            cb.verify(self.root)

    def test_invalid_entries(self):
        original = self.manifest.read_bytes()
        for line in [original, b"bad", b"a"*64 + b"  ../report.md"]:
            self.manifest.write_bytes(original + line)
            with self.assertRaises(ValueError):
                cb.verify(self.root)

    def test_subdirectory(self):
        (self.root / "other").mkdir()
        with self.assertRaisesRegex(ValueError, "directory"):
            cb.verify(self.root)

    def test_cli_failure(self):
        (self.root / "triage.json").unlink()
        proc = subprocess.run([sys.executable, str(SCRIPTS / "check_bundle.py"),
                               str(self.root), "--json"], capture_output=True)
        self.assertEqual(proc.returncode, 1)
        self.assertFalse(json.loads(proc.stdout)["ok"])
