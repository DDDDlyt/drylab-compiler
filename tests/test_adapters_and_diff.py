"""Synthetic table import, bundle comparisons, and CLI integration tests."""

import contextlib
import csv
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from drylab_compiler.adapters import ALIASES, import_nfcore_multiqc
from drylab_compiler.cli import main
from drylab_compiler.compiler import compile_manifest
from drylab_compiler.diff import diff_bundles, render_diff_markdown

DEMO = Path(__file__).resolve().parents[1] / "examples" / "nfcore_multiqc_demo"


class AdapterDiffTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.sheet = self.root / "samples.csv"
        self.stats = self.root / "stats.txt"
        self.sheet.write_bytes((DEMO / "samplesheet.csv").read_bytes())
        self.stats.write_bytes((DEMO / "multiqc_general_stats.txt").read_bytes())

    def load(self, **kwargs):
        return import_nfcore_multiqc(self.sheet, self.stats, "SYN_DEMO", **kwargs)

    def call(self, args):
        with contextlib.redirect_stdout(io.StringIO()) as output:
            code = main(args)
        return code, output.getvalue()

    def test_aliases_and_balanced_fixture(self):
        m = self.load()
        self.assertEqual(len(m["samples"]), 8)
        self.assertEqual(compile_manifest(m, self.root / "bundle")["status"], "PASS")

    def test_defaults_and_standard_csv(self):
        self.sheet.write_text("sample_id,condition\nSYN_A,control\nSYN_B,control\n", encoding="utf-8")
        self.stats.write_text("sample_id,rin,total_reads,q30_pct,mapping_rate_pct,rrna_pct,duplication_pct\n"
                              "SYN_B,8,25000000,92,90,5,20\nSYN_A,8,25000000,92,90,5,20\n", encoding="utf-8")
        m = self.load()
        self.assertEqual([r["replicate"] for r in m["design"]], [1, 2])
        self.assertEqual(m["samples"][0]["sample_id"], "SYN_A")
        self.assertEqual(m["samples"][0]["strandedness"], "auto")

    def test_invalid_tables(self):
        original = self.stats.read_text(encoding="utf-8")
        for content in (original.replace("SYN_CTRL_01", "SYN_UNKNOWN"),
                        original.replace("SYN_CTRL_02", "SYN_CTRL_01"),
                        original.replace("\t8\t", "\tnan\t"),
                        original.replace("\t8\t", "\t\t"),
                        original.replace("\trin\t", "\tother\t"),
                        original + "SYN_EXTRA\t8\n", "", 'Sample,rin\n"unterminated'):
            with self.subTest(content=content[:25]):
                self.stats.write_text(content, encoding="utf-8")
                with self.assertRaises(ValueError):
                    self.load()

    def test_invalid_design_and_privacy(self):
        original = self.sheet.read_text(encoding="utf-8")
        for content in (original.replace(",1,", ",1.5,"), original.replace("batch_1", ""),
                        original.replace("control", "patient_name"), original.replace("condition", "other")):
            self.sheet.write_text(content, encoding="utf-8")
            with self.assertRaises(ValueError):
                self.load()
        self.sheet.write_text(original, encoding="utf-8")
        with self.assertRaises(ValueError):
            self.load(synthetic=False)

    def bundles(self):
        m = self.load()
        a, b = self.root / "a", self.root / "b"
        compile_manifest(m, a, fixed_timestamp="2026-12-10T00:00:00Z")
        m["samples"][0]["rin"] = 6
        compile_manifest(m, b, fixed_timestamp="2026-12-10T00:00:00Z")
        return a, b

    def test_diff_and_reverse(self):
        a, b = self.bundles()
        d = diff_bundles(a, b)
        self.assertEqual(d["status_change"], {"from": "PASS", "to": "WARN", "changed": True})
        self.assertEqual(d["added_reason_codes"], ["QC_RIN_WARN"])
        self.assertEqual(d["sample_deltas"]["SYN_CTRL_01"], {"added": ["rin:WARN"], "removed": []})
        self.assertEqual(len(d["file_checksum_changes"]), 4)
        self.assertEqual(diff_bundles(b, a)["removed_reason_codes"], ["QC_RIN_WARN"])
        self.assertEqual(diff_bundles(a, a)["file_checksum_changes"], {})
        self.assertEqual(d, diff_bundles(a, b))
        self.assertIn("QC_RIN_WARN", render_diff_markdown(d))

    def test_invalid_bundle(self):
        a, b = self.bundles()
        with self.assertRaises(ValueError):
            diff_bundles(self.root / "missing", b)
        (a / "precheck.json").write_text("[]", encoding="utf-8")
        with self.assertRaises(ValueError):
            diff_bundles(a, b)
        self.assertEqual(self.call(["diff", str(a), str(b)])[0], 2)

    def test_checksum_add_remove_and_unsafe_entry(self):
        a, b = self.bundles()
        checksum = b / "checksums.sha256"
        original = checksum.read_text(encoding="utf-8")
        checksum.write_text(original + "0" * 64 + "  extra.txt\n", encoding="utf-8")
        self.assertEqual(diff_bundles(a, b)["file_checksum_changes"]["extra.txt"]["change"], "added")
        self.assertEqual(diff_bundles(b, a)["file_checksum_changes"]["extra.txt"]["change"], "removed")
        checksum.write_text(original + "0" * 64 + "  ../outside\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            diff_bundles(a, b)

    def test_cli_import_and_diff(self):
        args = ["import-csv", "--samplesheet", str(self.sheet), "--multiqc", str(self.stats),
                "--cohort-id", "SYN_DEMO", "--out", str(self.root / "import"),
                "--compile-out", str(self.root / "compiled"), "--no-kb",
                "--fixed-timestamp", "2026-12-10T00:00:00Z"]
        self.assertEqual(self.call(args)[0], 0)
        self.assertTrue((self.root / "import" / "manifest.json").is_file())
        a, b = self.bundles()
        code, output = self.call(["diff", str(a), str(b)])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(output), diff_bundles(a, b))
        out = self.root / "diff.md"
        self.assertEqual(self.call(["diff", str(a), str(b), "--format", "md", "--out", str(out)])[0], 0)
        self.assertEqual(out.read_text(encoding="utf-8"), render_diff_markdown(diff_bundles(a, b)))


if __name__ == "__main__":
    unittest.main()
