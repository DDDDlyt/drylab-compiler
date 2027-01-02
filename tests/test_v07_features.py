"""Tests for drylab-compiler v0.7.0 pure-stdlib PCA, correlation heatmap, and MA-plot."""

import json
from pathlib import Path
import tempfile
import unittest

from drylab_compiler import count_matrix, de_audit, fixtures


class TestV07Features(unittest.TestCase):
    def _make_separated_cohort(self, tmp: str) -> tuple[dict, Path]:
        design = [
            {"sample_id": "C1", "condition": "ctrl", "batch": "B1", "replicate": 1},
            {"sample_id": "C2", "condition": "ctrl", "batch": "B2", "replicate": 2},
            {"sample_id": "T1", "condition": "treat", "batch": "B1", "replicate": 1},
            {"sample_id": "T2", "condition": "treat", "batch": "B2", "replicate": 2},
        ]
        samples = [
            {
                "sample_id": d["sample_id"],
                "rin": 8.5,
                "total_reads": 25_000_000,
                "q30_pct": 92.0,
                "mapping_rate_pct": 90.0,
                "rrna_pct": 2.0,
                "duplication_pct": 18.0,
                "strandedness": "reverse",
            }
            for d in design
        ]
        manifest = {
            "cohort_id": "pca_demo",
            "synthetic": True,
            "organism": "Bombyx mori",
            "assay": "RNA-seq",
            "design": design,
            "samples": samples,
        }
        rows = ["gene_id\tC1\tC2\tT1\tT2"]
        for i in range(40):
            if i < 20:
                rows.append(f"G{i:02d}\t{1200 + i * 20}\t{1180 + i * 20}\t{40 + i}\t{45 + i}")
            else:
                rows.append(f"G{i:02d}\t{45 + i}\t{50 + i}\t{1200 + i * 20}\t{1220 + i * 20}")
        mpath = Path(tmp) / "counts.tsv"
        mpath.write_text("\n".join(rows) + "\n", encoding="utf-8")
        return manifest, mpath

    def test_pca_and_correlation_matrix_deterministic_and_accurate(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifest, mpath = self._make_separated_cohort(tmp)
            rep1 = count_matrix.audit_count_matrix(manifest, mpath)
            rep2 = count_matrix.audit_count_matrix(manifest, mpath)
            self.assertEqual(rep1["pca"], rep2["pca"])
            self.assertEqual(rep1["correlation_matrix"], rep2["correlation_matrix"])

            pca = rep1["pca"]
            self.assertGreaterEqual(pca["pc1_var_pct"], 0.0)
            self.assertGreaterEqual(pca["pc2_var_pct"], 0.0)
            self.assertLessEqual(pca["pc1_var_pct"] + pca["pc2_var_pct"], 100.01)
            self.assertGreater(pca["pc1_var_pct"], 90.0)
            pts = {p["sample_id"]: p for p in pca["points"]}
            # Same-condition samples share PC1 sign; opposite conditions differ in sign.
            self.assertGreater(pts["C1"]["pc1"] * pts["C2"]["pc1"], 0.0)
            self.assertGreater(pts["T1"]["pc1"] * pts["T2"]["pc1"], 0.0)
            self.assertLess(pts["C1"]["pc1"] * pts["T1"]["pc1"], 0.0)

            cm = rep1["correlation_matrix"]
            self.assertEqual(cm["samples"], ["C1", "C2", "T1", "T2"])
            mat = cm["matrix"]
            for i in range(4):
                self.assertEqual(mat[i][i], 1.0)
                for j in range(4):
                    self.assertEqual(mat[i][j], mat[j][i])

            html1 = count_matrix.render_count_audit_html(rep1)
            html2 = count_matrix.render_count_audit_html(rep2)
            self.assertEqual(html1, html2)
            self.assertIn('aria-label="Sample PCA plot"', html1)
            self.assertIn('aria-label="Sample correlation heatmap"', html1)
            self.assertNotIn("<script", html1.lower())

    def test_ma_plot_rendered_when_basemean_present_and_omitted_when_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = fixtures.generate_synthetic_fixture("clean", 7, tmp, num_genes=30)
            manifest = json.loads(Path(fx["manifest_path"]).read_text(encoding="utf-8"))

            de_with_base = Path(tmp) / "de_base.tsv"
            de_with_base.write_text(
                "gene_id\tbaseMean\tlog2FoldChange\tpvalue\tpadj\n"
                "G1\t100.0\t2.5\t0.0001\t0.001\n"
                "G2\t250.0\t-2.1\t0.0002\t0.002\n"
                "G3\t12.0\t0.2\t0.5\t0.8\n",
                encoding="utf-8",
            )
            rep_base = de_audit.audit_de_table(manifest, de_with_base)
            self.assertEqual(len(rep_base["ma_points"]), 3)
            html_base = de_audit.render_de_audit_html(rep_base)
            self.assertIn('aria-label="MA plot"', html_base)
            self.assertIn("log10(baseMean + 1)", html_base)
            self.assertNotIn("<script", html_base.lower())

            de_no_base = Path(tmp) / "de_nobase.tsv"
            de_no_base.write_text(
                "gene_id\tlog2FoldChange\tpvalue\tpadj\n"
                "G1\t2.5\t0.0001\t0.001\n",
                encoding="utf-8",
            )
            rep_no = de_audit.audit_de_table(manifest, de_no_base)
            self.assertEqual(rep_no["ma_points"], [])
            html_no = de_audit.render_de_audit_html(rep_no)
            self.assertNotIn('aria-label="MA plot"', html_no)
