"""Tests for drylab-compiler v0.3 modules and CLI subcommands."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from drylab_compiler import cli
from drylab_compiler.adapters import import_star_fastqc_dir
from drylab_compiler.batch import compile_batch
from drylab_compiler.count_matrix import audit_count_matrix, render_count_audit_markdown
from drylab_compiler.fixtures import generate_synthetic_fixture


def _sample_manifest(cohort_id="syn_cohort"):
    design = [
        {"sample_id": "ctrl_1", "condition": "control", "batch": "b1", "replicate": 1},
        {"sample_id": "ctrl_2", "condition": "control", "batch": "b2", "replicate": 2},
        {"sample_id": "trt_1", "condition": "treated", "batch": "b1", "replicate": 1},
        {"sample_id": "trt_2", "condition": "treated", "batch": "b2", "replicate": 2},
    ]
    samples = [
        {
            "sample_id": row["sample_id"],
            "rin": 8.3,
            "total_reads": 25000000,
            "q30_pct": 92.0,
            "mapping_rate_pct": 90.0,
            "rrna_pct": 5.0,
            "duplication_pct": 20.0,
            "strandedness": "reverse",
        }
        for row in design
    ]
    return {
        "cohort_id": cohort_id,
        "synthetic": True,
        "organism": "Homo sapiens (synthetic)",
        "assay": "RNA-seq",
        "design": design,
        "samples": samples,
    }


class TestCountMatrixAudit(unittest.TestCase):
    def test_clean_tsv_matrix_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            matrix = Path(tmp) / "counts.tsv"
            rows = ["gene_id\tctrl_1\tctrl_2\ttrt_1\ttrt_2"]
            for i in range(1, 51):
                c1 = 400 + i * 10
                c2 = 410 + i * 11
                t1 = 500 + i * 12
                t2 = 515 + i * 13
                rows.append(f"SYN_G{i:03d}\t{c1}\t{c2}\t{t1}\t{t2}")
            matrix.write_text("\n".join(rows) + "\n", encoding="utf-8")
            report = audit_count_matrix(_sample_manifest(), matrix)
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(report["num_genes"], 50)
            self.assertEqual(report["reason_codes"], [])
            for m in report["per_sample_metrics"]:
                self.assertGreater(m["library_size"], 10000)
                self.assertEqual(m["zero_inflation_pct"], 0.0)
                self.assertGreater(m["within_condition_corr"], 0.99)
            md = render_count_audit_markdown(report)
            self.assertIn("# Count Matrix QC Audit", md)
            self.assertIn("Status: PASS", md)

    def test_outlier_correlation_flags_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            matrix = Path(tmp) / "counts.csv"
            rows = ["gene_id,ctrl_1,ctrl_2,trt_1,trt_2"]
            for i in range(1, 41):
                c1 = 300 + i * 15
                c2 = 305 + i * 15
                t1 = 300 + i * 20
                # Completely inverted pattern for trt_2
                t2 = 300 + (41 - i) * 20
                rows.append(f"SYN_G{i:03d},{c1},{c2},{t1},{t2}")
            matrix.write_text("\n".join(rows) + "\n", encoding="utf-8")
            report = audit_count_matrix(_sample_manifest(), matrix)
            self.assertEqual(report["status"], "FAIL")
            self.assertIn("MATRIX_OUTLIER_CORR", report["reason_codes"])

    def test_low_library_zero_inflation_and_top10_dominance(self):
        with tempfile.TemporaryDirectory() as tmp:
            matrix = Path(tmp) / "counts.tsv"
            rows = ["gene_id\tctrl_1\tctrl_2\ttrt_1\ttrt_2"]
            for i in range(1, 31):
                # ctrl_1 has tiny library (<1000), >85% zeros, and 1 gene dominating >65%
                c1 = 500 if i == 1 else 0
                c2 = 500 + i * 10
                t1 = 500 + i * 10
                t2 = 500 + i * 10
                rows.append(f"SYN_G{i:03d}\t{c1}\t{c2}\t{t1}\t{t2}")
            matrix.write_text("\n".join(rows) + "\n", encoding="utf-8")
            report = audit_count_matrix(_sample_manifest(), matrix)
            self.assertEqual(report["status"], "FAIL")
            self.assertIn("MATRIX_LOW_LIBRARY_SIZE", report["reason_codes"])
            self.assertIn("MATRIX_HIGH_ZERO_INFLATION", report["reason_codes"])
            self.assertIn("MATRIX_TOP_GENE_DOMINANCE", report["reason_codes"])

    def test_rejects_mismatched_columns_negative_counts_and_pii(self):
        manifest = _sample_manifest()
        with tempfile.TemporaryDirectory() as tmp:
            bad_cols = Path(tmp) / "bad_cols.tsv"
            bad_cols.write_text("gene_id\tctrl_1\tctrl_2\nSYN_1\t10\t20\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                audit_count_matrix(manifest, bad_cols)

            neg = Path(tmp) / "neg.tsv"
            neg.write_text("gene_id\tctrl_1\tctrl_2\ttrt_1\ttrt_2\nSYN_1\t-1\t10\t10\t10\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                audit_count_matrix(manifest, neg)

            pii = Path(tmp) / "pii.tsv"
            pii.write_text("gene_id\tctrl_1\tctrl_2\ttrt_1\ttrt_2\npatient_id_01\t10\t10\t10\t10\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                audit_count_matrix(manifest, pii)


class TestStarFastqcAdapter(unittest.TestCase):
    def test_import_star_fastqc_dir_valid_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ss = root / "samplesheet.csv"
            ss.write_text(
                "sample_id,condition,batch,replicate,strandedness\n"
                "s1,control,b1,1,reverse\n"
                "s2,treated,b1,1,reverse\n",
                encoding="utf-8",
            )
            mdir = root / "metrics"
            mdir.mkdir()
            for sid, reads, uniq in (("s1", 22000000, "88.50%"), ("s2", 24000000, "91.20%")):
                (mdir / f"{sid}.Log.final.out").write_text(
                    f"Number of input reads |\t{reads}\n"
                    f"Uniquely mapped reads % |\t{uniq}\n",
                    encoding="utf-8",
                )
                (mdir / f"{sid}.qc.json").write_text(
                    json.dumps({"rin": 8.4, "q30_pct": 92.5, "rrna_pct": 4.2, "duplication_pct": 19.0}),
                    encoding="utf-8",
                )
            manifest = import_star_fastqc_dir(ss, mdir, "syn_star")
            self.assertEqual(manifest["cohort_id"], "syn_star")
            self.assertEqual(manifest["samples"][0]["total_reads"], 22000000.0)
            self.assertEqual(manifest["samples"][1]["mapping_rate_pct"], 91.2)

            (mdir / "s2.Log.final.out").unlink()
            with self.assertRaises(ValueError):
                import_star_fastqc_dir(ss, mdir, "syn_star")


class TestFixturesAndBatch(unittest.TestCase):
    def test_all_presets_and_determinism(self):
        with tempfile.TemporaryDirectory() as tmp:
            r1 = generate_synthetic_fixture("clean", 42, Path(tmp) / "c1")
            r2 = generate_synthetic_fixture("clean", 42, Path(tmp) / "c2")
            self.assertEqual(r1["precheck_status"], "PASS")
            self.assertEqual(r1["count_audit_status"], "PASS")
            self.assertEqual(
                (Path(tmp) / "c1" / "manifest.json").read_bytes(),
                (Path(tmp) / "c2" / "manifest.json").read_bytes(),
            )
            self.assertEqual(
                (Path(tmp) / "c1" / "counts.tsv").read_bytes(),
                (Path(tmp) / "c2" / "counts.tsv").read_bytes(),
            )

            deg = generate_synthetic_fixture("degraded", 7, Path(tmp) / "deg")
            self.assertIn(deg["precheck_status"], ("WARN", "FAIL"))
            self.assertIn(deg["count_audit_status"], ("WARN", "FAIL"))

            conf = generate_synthetic_fixture("confounded", 7, Path(tmp) / "conf")
            self.assertEqual(conf["precheck_status"], "FAIL")

            out = generate_synthetic_fixture("outlier", 7, Path(tmp) / "out")
            self.assertEqual(out["count_audit_status"], "FAIL")

    def test_compile_batch_sorting_html_and_duplicate_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            examples = Path(__file__).resolve().parents[1] / "examples" / "synthetic_rnaseq_cohort"
            paths = [
                examples / "clean_pass.json",
                examples / "degraded_rin_warn.json",
                examples / "batch_confounded_fail.json",
            ]
            out_dir = root / "batch_out"
            summary = compile_batch(
                paths,
                out_dir,
                kb_client=None,
                fixed_timestamp="2026-01-01T00:00:00Z",
                emit_html=True,
            )
            self.assertEqual(summary["overall_status"], "FAIL")
            self.assertEqual(summary["total_cohorts"], 3)
            self.assertEqual([c["status"] for c in summary["cohorts"]], ["FAIL", "WARN", "PASS"])
            self.assertTrue((out_dir / "batch_summary.json").is_file())
            self.assertTrue((out_dir / "batch_summary.md").is_file())
            html_body = (out_dir / "batch_summary.html").read_text(encoding="utf-8")
            self.assertIn("Drylab Batch QC Summary", html_body)
            self.assertNotIn("<script", html_body.lower())

            with self.assertRaises(ValueError):
                compile_batch([examples / "clean_pass.json", examples / "clean_pass.json"], root / "dup")


class TestCliV03(unittest.TestCase):
    def test_cli_subcommands_exit_codes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fix_dir = root / "fix_out"
            rc_gen = cli.main([
                "generate-fixture", "--preset", "outlier", "--seed", "9", "--out", str(fix_dir),
            ])
            self.assertEqual(rc_gen, 0)
            rc_audit = cli.main([
                "audit-counts",
                str(fix_dir / "manifest.json"),
                "--matrix",
                str(fix_dir / "counts.tsv"),
                "--format",
                "md",
                "--out",
                str(root / "audit.md"),
            ])
            self.assertEqual(rc_audit, 1)
            self.assertIn("MATRIX_OUTLIER_CORR", (root / "audit.md").read_text(encoding="utf-8"))

            in_dir = root / "manifests"
            in_dir.mkdir()
            (in_dir / "a.json").write_text((fix_dir / "manifest.json").read_text(encoding="utf-8"), encoding="utf-8")
            rc_batch = cli.main([
                "batch", "--in-dir", str(in_dir), "--out", str(root / "batch"), "--no-kb",
                "--fixed-timestamp", "2026-01-01T00:00:00Z", "--html",
            ])
            self.assertEqual(rc_batch, 0)


if __name__ == "__main__":
    unittest.main()
