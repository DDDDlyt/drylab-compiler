"""Bundle integrity and CLI integration without external KB access."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from tests import manifest
from drylab_compiler import cli
from drylab_compiler.compiler import compile_manifest

STAMP = "2026-12-10T00:00:00Z"
FILES = {"precheck.json", "triage.json", "report.md", "bundle.json", "checksums.sha256"}


class TemporaryCase(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="drylab-tests-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.out = self.root / "output"


class CompilerTests(TemporaryCase):
    def compile(self, m=None, out=None):
        return compile_manifest(manifest() if m is None else m,
                                self.out if out is None else out,
                                kb_client=None, fixed_timestamp=STAMP)

    def test_five_output_files(self):
        bundle = self.compile()
        self.assertEqual({p.name for p in self.out.iterdir()}, FILES)
        self.assertEqual(bundle["status"], "PASS")
        self.assertEqual(bundle["generated_at"], STAMP)
        self.assertEqual(json.loads((self.out / "bundle.json").read_text()), bundle)
        report = (self.out / "report.md").read_text(encoding="utf-8")
        self.assertIn("| Fact / evidence | Inference | Risk | Recommendation |", report)

    def test_sha256(self):
        bundle = self.compile()
        lines = (self.out / "checksums.sha256").read_text().splitlines()
        entries = [line.split("  ", 1) for line in lines]
        self.assertEqual(len(entries), 4)
        self.assertEqual({name for digest, name in entries}, FILES - {"checksums.sha256"})
        self.assertEqual(set(bundle["files"]), FILES - {"checksums.sha256", "bundle.json"})
        for digest, name in entries:
            actual = hashlib.sha256((self.out / name).read_bytes()).hexdigest()
            self.assertEqual(actual, digest)
            if name in bundle["files"]:
                self.assertEqual(actual, bundle["files"][name])

    def test_fixed_timestamp_identical_bytes(self):
        self.compile()
        other = self.root / "second"
        self.compile(out=other)
        for name in FILES:
            with self.subTest(name=name):
                self.assertEqual((self.out / name).read_bytes(), (other / name).read_bytes())

    def test_bad_cohort_ids(self):
        for value in ("../escape", "a/b", "a\\b", "a\0b", "..", "", " ", None, 12):
            with self.subTest(value=value):
                m = manifest()
                m["cohort_id"] = value
                with self.assertRaises(ValueError):
                    self.compile(m)
                self.assertFalse(self.out.exists())

    def test_invalid_output_paths(self):
        for value in ("", " ", "bad\0path", 42):
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.compile(out=value)
        regular = self.root / "regular.txt"
        regular.write_text("keep", encoding="utf-8")
        with self.assertRaises(ValueError):
            self.compile(out=regular)
        self.assertEqual(regular.read_text(), "keep")

    def test_schema_failure_no_partial_bundle(self):
        m = manifest()
        del m["samples"]
        with self.assertRaisesRegex(ValueError, "samples must be non-empty list"):
            self.compile(m)
        self.assertFalse(self.out.exists())

    def test_privacy_failure_no_partial_bundle(self):
        m = manifest()
        m["patient_name"] = "synthetic"
        self.out.mkdir()
        sentinel = self.out / "keep.txt"
        sentinel.write_text("unchanged")
        with self.assertRaisesRegex(ValueError, "PRIVACY_BLOCKED"):
            self.compile(m)
        self.assertEqual(list(self.out.iterdir()), [sentinel])
        self.assertEqual(sentinel.read_text(), "unchanged")


class CLITests(TemporaryCase):
    def invoke(self, command, m=None):
        source = self.root / "input.json"
        source.write_text(json.dumps(manifest() if m is None else m), encoding="utf-8")
        args = [command, str(source)]
        if command == "run":
            args += ["--out", str(self.out), "--no-kb", "--fixed-timestamp", STAMP]
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            code = cli.main(args)
        return code, json.loads(output.getvalue())

    def test_validate_valid(self):
        self.assertEqual(self.invoke("validate"), (0, {"valid": True, "errors": []}))

    def test_validate_invalid(self):
        code, body = self.invoke("validate", {})
        self.assertEqual(code, 2)
        self.assertFalse(body["valid"])
        self.assertTrue(body["errors"])

    def test_run_pass(self):
        code, body = self.invoke("run")
        self.assertEqual((code, body["status"]), (0, "PASS"))

    def test_run_warn(self):
        m = manifest()
        m["samples"][0]["rin"] = 6
        code, body = self.invoke("run", m)
        self.assertEqual((code, body["status"]), (0, "WARN"))

    def test_run_fail(self):
        m = manifest()
        m["samples"][0]["rin"] = 4
        code, body = self.invoke("run", m)
        self.assertEqual((code, body["status"]), (1, "FAIL"))

    def test_run_invalid(self):
        code, body = self.invoke("run", {})
        self.assertEqual(code, 2)
        self.assertFalse(body["valid"])
        self.assertFalse(self.out.exists())

    def test_no_kb_and_timestamp(self):
        with patch.object(cli, "KBClient", side_effect=AssertionError("KB must stay disabled")):
            code, body = self.invoke("run")
        self.assertEqual(code, 0)
        self.assertEqual(body["generated_at"], STAMP)
        assessment = json.loads((self.out / "triage.json").read_text())
        self.assertEqual(assessment["kb"], {"status": "disabled"})
        self.assertIn(STAMP, (self.out / "report.md").read_text())

    def test_demo(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            code = cli.main(["demo", "--out", str(self.out), "--no-kb", "--fixed-timestamp", STAMP])
        self.assertEqual(code, 0)
        body = json.loads(output.getvalue())
        self.assertEqual(body["status"], "PASS")
        self.assertEqual({p.name for p in self.out.iterdir()}, FILES)

    def test_malformed_json(self):
        source = self.root / "broken.json"
        source.write_text("{broken")
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            code = cli.main(["validate", str(source)])
        self.assertEqual(code, 2)
        self.assertFalse(json.loads(output.getvalue())["valid"])

    def test_process_exit_code(self):
        source = self.root / "input.json"
        source.write_text(json.dumps(manifest()), encoding="utf-8")
        # Run the real module entry point without relying on PYTHONPATH or installation.
        bootstrap = ("import runpy,sys;sys.path.insert(0,sys.argv.pop(1));"
                     "runpy.run_module('drylab_compiler.cli',run_name='__main__')")
        src = Path(__file__).resolve().parents[1] / "src"
        result = subprocess.run([sys.executable, "-c", bootstrap, str(src), "validate", str(source)],
                                capture_output=True, text=True, timeout=15)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(json.loads(result.stdout)["valid"])
