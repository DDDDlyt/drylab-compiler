"""Tests for drylab-compiler v0.6.0 QC and governance upgrades."""

from pathlib import Path
import tempfile
import unittest

from drylab_compiler import count_matrix, de_audit, fixtures, precheck, privacy_lint


class TestV06Features(unittest.TestCase):
    def test_chi_fisher_exact_2x2_and_small_expected(self):
        res = precheck._chi([[4, 0], [0, 4]])
        self.assertEqual(res["status"], "FAIL")
        self.assertTrue(res["small_expected_warning"])
        self.assertEqual(res["min_expected"], 2.0)
        self.assertIsNotNone(res["fisher_exact_p_value"])
        self.assertLess(res["fisher_exact_p_value"], 0.05)

        res3 = precheck._chi([[3, 0, 1], [0, 3, 1]])
        self.assertIsNone(res3["fisher_exact_p_value"])
        self.assertTrue(res3["small_expected_warning"])

    def test_human_genome_markers_blocked_for_public_geo(self):
        for marker in ("hg38_gene", "GRCh37_chr1", "人类样本"):
            errs = privacy_lint.lint({
                "synthetic": False,
                "governance": "public_non_human_geo",
                "geo_accession": "GSE123456",
                "organism": "Mus musculus",
                "note": marker,
            })
            self.assertTrue(any("PRIVACY_BLOCKED" in e for e in errs), marker)

    def test_geo_governance_propagated_into_matrix_and_de_audit(self):
        manifest = {
            "cohort_id": "geo_leak_check",
            "synthetic": False,
            "governance": "public_non_human_geo",
            "geo_accession": "GSE123456",
            "organism": "Mus musculus",
            "assay": "bulk_rna_seq",
            "design": [
                {"sample_id": "S1", "condition": "ctrl", "batch": "B1", "replicate": 1},
                {"sample_id": "S2", "condition": "ctrl", "batch": "B2", "replicate": 2},
                {"sample_id": "S3", "condition": "treat", "batch": "B1", "replicate": 1},
                {"sample_id": "S4", "condition": "treat", "batch": "B2", "replicate": 2},
            ],
            "samples": [
                {"sample_id": f"S{i}", "rin": 8.5, "total_reads": 30_000_000,
                 "q30_pct": 92.0, "mapping_rate_pct": 90.0, "rrna_pct": 2.0,
                 "duplication_pct": 20.0, "strandedness": "reverse"}
                for i in range(1, 5)
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            mpath = Path(tmp) / "counts.tsv"
            mpath.write_text("gene_id\tS1\tS2\tS3\tS4\nhg38_TP53\t100\t100\t100\t100\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                count_matrix.audit_count_matrix(manifest, mpath)

            dpath = Path(tmp) / "de.tsv"
            dpath.write_text(
                "gene_id\tlog2FoldChange\tpvalue\tpadj\nhg38_TP53\t1.0\t0.01\t0.05\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                de_audit.audit_de_table(manifest, dpath)

    def test_sample_swap_detection_in_count_matrix(self):
        manifest = {
            "cohort_id": "swap_demo",
            "synthetic": True,
            "organism": "Mus musculus",
            "assay": "bulk_rna_seq",
            "design": [
                {"sample_id": "C1", "condition": "ctrl", "batch": "B1", "replicate": 1},
                {"sample_id": "C2", "condition": "ctrl", "batch": "B2", "replicate": 2},
                {"sample_id": "T1", "condition": "treat", "batch": "B1", "replicate": 1},
                {"sample_id": "T2", "condition": "treat", "batch": "B2", "replicate": 2},
            ],
            "samples": [
                {"sample_id": sid, "rin": 8.5, "total_reads": 30_000_000,
                 "q30_pct": 92.0, "mapping_rate_pct": 90.0, "rrna_pct": 2.0,
                 "duplication_pct": 20.0, "strandedness": "reverse"}
                for sid in ("C1", "C2", "T1", "T2")
            ],
        }
        # C2 and T2 are swapped: C1 matches T2, T1 matches C2.
        rows = ["gene_id\tC1\tC2\tT1\tT2"]
        for i in range(20):
            if i < 10:
                rows.append(f"G{i}\t{1000 + i * 50}\t{10 + i}\t{10 + i}\t{1000 + i * 50}")
            else:
                rows.append(f"G{i}\t{10 + i}\t{1000 + i * 50}\t{1000 + i * 50}\t{10 + i}")
        with tempfile.TemporaryDirectory() as tmp:
            mpath = Path(tmp) / "swap.tsv"
            mpath.write_text("\n".join(rows) + "\n", encoding="utf-8")
            rep = count_matrix.audit_count_matrix(manifest, mpath)
        self.assertIn("MATRIX_POSSIBLE_SAMPLE_SWAP", rep["reason_codes"])
        self.assertTrue(all(m["between_condition_corr"] is not None for m in rep["per_sample_metrics"]))

    def test_de_audit_na_pvalue_lfc_and_right_skew_and_nonfinite_threshold(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = fixtures.generate_synthetic_fixture("clean", 1, tmp, num_genes=20)
            import json
            manifest = json.loads(Path(fx["manifest_path"]).read_text(encoding="utf-8"))
            de_path = Path(tmp) / "de_na.tsv"
            lines = ["gene_id\tlog2FoldChange\tpvalue\tpadj"]
            lines.append("G_NA1\tNA\tNA\tNA")
            lines.append("G_NA2\t0.5\tNA\tNA")
            for i in range(100):
                pv = 0.95 if i < 60 else (0.05 if i < 70 else 0.5)
                lines.append(f"G_{i}\t0.2\t{pv}\t{pv}")
            de_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

            rep = de_audit.audit_de_table(manifest, de_path)
            self.assertEqual(rep["na_pvalue_count"], 2)
            self.assertEqual(rep["na_lfc_count"], 1)
            self.assertIn("DE_PVALUE_RIGHT_SKEW", rep["reason_codes"])

            with self.assertRaises(ValueError):
                de_audit.audit_de_table(manifest, de_path, lfc_threshold=float("nan"))
            with self.assertRaises(ValueError):
                de_audit.audit_de_table(manifest, de_path, padj_threshold=float("inf"))


if __name__ == "__main__":
    unittest.main()
