"""Tests for drylab-compiler v0.4 DE QC, SVG volcano plot, count HTML, and CLI."""

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from drylab_compiler import cli
from drylab_compiler.batch import compile_batch
from drylab_compiler.count_matrix import audit_count_matrix, render_count_audit_html
from drylab_compiler.de_audit import audit_de_table, render_de_audit_html, render_de_audit_markdown
from drylab_compiler.fixtures import generate_synthetic_fixture


def _manifest(cohort_id="syn_de"):
    return {
        "cohort_id": cohort_id,
        "synthetic": True,
        "organism": "Homo sapiens (synthetic)",
        "assay": "RNA-seq",
        "design": [
            {"sample_id": "c1", "condition": "control", "batch": "b1", "replicate": 1},
            {"sample_id": "c2", "condition": "control", "batch": "b2", "replicate": 2},
            {"sample_id": "t1", "condition": "treated", "batch": "b1", "replicate": 1},
            {"sample_id": "t2", "condition": "treated", "batch": "b2", "replicate": 2},
        ],
        "samples": [
            {
                "sample_id": sid,
                "rin": 8.2,
                "total_reads": 25000000,
                "q30_pct": 92.0,
                "mapping_rate_pct": 90.0,
                "rrna_pct": 5.0,
                "duplication_pct": 20.0,
                "strandedness": "reverse",
            }
            for sid in ("c1", "c2", "t1", "t2")
        ],
    }


class TestDeAudit(unittest.TestCase):
    def test_deseq2_clean_pass_and_html_volcano(self):
        with tempfile.TemporaryDirectory() as tmp:
            de_tsv = Path(tmp) / "deseq2.tsv"
            rows = ["gene_id\tbaseMean\tlog2FoldChange\tpvalue\tpadj"]
            for i in range(1, 51):
                if i <= 4:
                    rows.append(f"SYN_G{i:03d}\t300\t2.1\t0.0001\t0.001")
                elif i <= 8:
                    rows.append(f"SYN_G{i:03d}\t300\t-2.0\t0.0002\t0.002")
                else:
                    pv = round(0.1 + (i - 9) * 0.02, 4)
                    rows.append(f"SYN_G{i:03d}\t120\t0.25\t{pv}\t{min(1.0, pv * 1.1):.4f}")
            de_tsv.write_text("\n".join(rows) + "\n", encoding="utf-8")
            report = audit_de_table(_manifest(), de_tsv)
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(report["sig_up"], 4)
            self.assertEqual(report["sig_down"], 4)
            self.assertEqual(report["sig_total"], 8)
            self.assertEqual(sum(b["count"] for b in report["pvalue_histogram"]), 50)
            md = render_de_audit_markdown(report)
            self.assertIn("# Differential Expression QC Audit", md)
            html = render_de_audit_html(report)
            self.assertIn("Volcano Plot", html)
            self.assertIn("P-value histogram", html)
            self.assertNotIn("<script", html.lower())

    def test_edger_aliases_and_xss_escaping(self):
        with tempfile.TemporaryDirectory() as tmp:
            de_csv = Path(tmp) / "edger.csv"
            rows = [
                "gene,logFC,PValue,FDR,logCPM",
                '"SYN_<script>alert(1)</script>",2.4,0.0001,0.002,6.2',
                "SYN_G2,-2.1,0.0002,0.003,5.8",
                "SYN_G3,0.1,0.5,NA,2.0",
                *[f"SYN_BG_{i},0.15,0.65,0.75,4.0" for i in range(1, 8)],
            ]
            de_csv.write_text("\n".join(rows) + "\n", encoding="utf-8")
            report = audit_de_table(_manifest(), de_csv)
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(report["na_padj_count"], 1)
            html = render_de_audit_html(report)
            self.assertNotIn("<script>", html.lower())
            self.assertIn("&lt;script&gt;", html)

    def test_high_na_extreme_lfc_skew_and_excessive_sig(self):
        with tempfile.TemporaryDirectory() as tmp:
            de_tsv = Path(tmp) / "bad_de.tsv"
            rows = ["gene_id\tlog2FoldChange\tpvalue\tpadj"]
            for i in range(1, 25):
                lfc = 18.5 if i <= 10 else 2.2
                rows.append(f"SYN_UP_{i:02d}\t{lfc}\t0.0001\t0.001")
            for i in range(25, 95):
                rows.append(f"SYN_NA_{i:02d}\t0.1\t0.7\tNA")
            de_tsv.write_text("\n".join(rows) + "\n", encoding="utf-8")
            report = audit_de_table(_manifest(), de_tsv)
            self.assertEqual(report["status"], "FAIL")
            self.assertIn("DE_HIGH_NA_PADJ", report["reason_codes"])
            self.assertIn("DE_EXTREME_LFC_OUTLIERS", report["reason_codes"])
            self.assertIn("DE_SEVERE_DIRECTION_SKEW", report["reason_codes"])
            self.assertIn("DE_EXCESSIVE_SIGNIFICANT_FRACTION", report["reason_codes"])

    def test_rejects_out_of_range_pvalue_and_pii(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad_p = Path(tmp) / "bad_p.tsv"
            bad_p.write_text("gene_id\tlog2FoldChange\tpvalue\tpadj\nSYN_1\t1.2\t1.5\t0.1\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                audit_de_table(_manifest(), bad_p)

            pii_de = Path(tmp) / "pii.tsv"
            pii_de.write_text("gene_id\tlog2FoldChange\tpvalue\tpadj\nhospital_01\t1.2\t0.01\t0.05\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                audit_de_table(_manifest(), pii_de)


class TestCountHtmlAndCliV04(unittest.TestCase):
    def test_count_html_and_cli_audit_de(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fix = generate_synthetic_fixture("outlier", 11, root / "fix")
            self.assertEqual(fix["de_audit_status"], "FAIL")
            self.assertTrue(Path(fix["de_path"]).is_file())

            # Verify clean count matrix HTML
            clean = generate_synthetic_fixture("clean", 42, root / "clean")
            self.assertEqual(clean["de_audit_status"], "PASS")
            import json
            manifest = json.loads(Path(clean["manifest_path"]).read_text(encoding="utf-8"))
            c_rep = audit_count_matrix(manifest, clean["counts_path"])
            c_html = render_count_audit_html(c_rep)
            self.assertIn("Count Matrix QC Audit", c_html)
            self.assertNotIn("<script", c_html.lower())

            # CLI audit-counts --format html & audit-de --format html
            rc_counts = cli.main([
                "audit-counts", clean["manifest_path"], "--matrix", clean["counts_path"],
                "--format", "html", "--out", str(root / "counts.html"),
            ])
            self.assertEqual(rc_counts, 0)
            self.assertTrue((root / "counts.html").is_file())

            rc_de_fail = cli.main([
                "audit-de", fix["manifest_path"], "--de-table", fix["de_path"],
                "--format", "html", "--out", str(root / "de_fail.html"),
            ])
            self.assertEqual(rc_de_fail, 1)
            self.assertIn("Volcano Plot", (root / "de_fail.html").read_text(encoding="utf-8"))


class TestBatchOutputDirIsolationV04(unittest.TestCase):
    def test_rejects_reusing_non_empty_batch_output_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            examples = Path(__file__).resolve().parents[1] / "examples" / "synthetic_rnaseq_cohort"
            clean = examples / "clean_pass.json"
            degraded = examples / "degraded_rin_warn.json"

            dir_a = root / "dir_a"
            summary_a = compile_batch(
                [clean],
                dir_a,
                kb_client=None,
                fixed_timestamp="2026-01-01T00:00:00Z",
                emit_html=True,
            )
            self.assertEqual(summary_a["overall_status"], "PASS")
            self.assertIn("PASS", (dir_a / "batch_summary.html").read_text(encoding="utf-8"))
            snapshot_a = {
                p.relative_to(dir_a).as_posix(): p.read_bytes()
                for p in sorted(dir_a.rglob("*"))
                if p.is_file()
            }
            self.assertTrue(any(name.startswith("synthetic_clean_pass/") for name in snapshot_a))
            self.assertIn("batch_summary.html", snapshot_a)

            with self.assertRaises(ValueError) as ctx:
                compile_batch(
                    [degraded],
                    dir_a,
                    kb_client=None,
                    fixed_timestamp="2026-01-01T00:00:00Z",
                    emit_html=False,
                )
            self.assertIn("empty", str(ctx.exception))
            self.assertIn("fresh output directory", str(ctx.exception))

            snapshot_after = {
                p.relative_to(dir_a).as_posix(): p.read_bytes()
                for p in sorted(dir_a.rglob("*"))
                if p.is_file()
            }
            self.assertEqual(snapshot_after, snapshot_a)

            dir_b = root / "dir_b"
            summary_b = compile_batch(
                [degraded],
                dir_b,
                kb_client=None,
                fixed_timestamp="2026-01-01T00:00:00Z",
                emit_html=False,
            )
            self.assertEqual(summary_b["overall_status"], "WARN")
            self.assertIn("WARN", (dir_b / "batch_summary.json").read_text(encoding="utf-8"))
            self.assertIn("Overall Status: WARN", (dir_b / "batch_summary.md").read_text(encoding="utf-8"))
            self.assertFalse((dir_b / "batch_summary.html").exists())
            self.assertFalse((dir_b / "synthetic_clean_pass").exists())
            names_b = {p.relative_to(dir_b).as_posix() for p in dir_b.rglob("*") if p.is_file()}
            self.assertTrue(any(name.startswith("synthetic_degraded_rin_warn/") for name in names_b))


if __name__ == "__main__":
    unittest.main()
