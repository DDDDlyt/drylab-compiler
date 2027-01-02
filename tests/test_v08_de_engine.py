"""Tests for drylab-compiler v0.8.0 pure-stdlib DE engine and run-de CLI."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from drylab_compiler import cli, de_engine


def _manifest_3v3(synthetic=True, **extra):
    design = []
    samples = []
    for cond in ("control", "treated"):
        for rep in (1, 2, 3):
            sid = f"{cond}_{rep}"
            design.append({"sample_id": sid, "condition": cond, "batch": f"b{rep}", "replicate": rep})
            samples.append({
                "sample_id": sid,
                "rin": 8.6,
                "total_reads": 25_000_000,
                "q30_pct": 93.0,
                "mapping_rate_pct": 91.0,
                "rrna_pct": 3.0,
                "duplication_pct": 18.0,
                "strandedness": "reverse",
            })
    m = {
        "cohort_id": "syn_de_v08",
        "synthetic": synthetic,
        "organism": "Bombyx mori",
        "assay": "RNA-seq",
        "design": design,
        "samples": samples,
    }
    m.update(extra)
    return m


class TestV08DeEngine(unittest.TestCase):
    def test_student_t_and_bh_properties(self):
        self.assertEqual(de_engine.student_t_two_sided_p(0.0, 8.0), 1.0)
        self.assertAlmostEqual(de_engine.student_t_two_sided_p(2.306004, 8.0), 0.05, places=5)
        self.assertAlmostEqual(de_engine.student_t_two_sided_p(1.0, 1.0), 0.5, places=10)
        self.assertEqual(de_engine.student_t_two_sided_p(float("inf"), 8.0), de_engine.P_FLOOR)

        adj = de_engine.benjamini_hochberg([0.001, 0.02, 0.01, 0.8])
        self.assertAlmostEqual(adj[0], 0.004, places=10)
        self.assertAlmostEqual(adj[2], 0.02, places=10)
        self.assertLessEqual(adj[0], adj[2])
        self.assertLessEqual(adj[2], adj[1])
        self.assertLessEqual(adj[1], adj[3])

    def test_size_factors_recover_known_scaling(self):
        sids = ["control_1", "control_2", "treated_1", "treated_2"]
        mults = [1.0, 2.0, 3.0, 1.0]
        vectors = {sid: [20.0 * g * m for g in range(1, 21)] for sid, m in zip(sids, mults)}
        factors, n_pos = de_engine.compute_size_factors(sids, vectors)
        self.assertEqual(n_pos, 20)
        self.assertAlmostEqual(factors["control_2"] / factors["control_1"], 2.0, places=10)
        self.assertAlmostEqual(factors["treated_1"] / factors["control_1"], 3.0, places=10)

    def test_run_de_recovers_up_down_and_independent_filtering_and_cli_html(self):
        manifest = _manifest_3v3()
        lines = ["gene_id\tcontrol_1\tcontrol_2\tcontrol_3\ttreated_1\ttreated_2\ttreated_3"]
        lines.append("UP_1\t40\t44\t38\t640\t660\t620")
        lines.append("UP_2\t50\t48\t52\t520\t540\t500")
        lines.append("DOWN_1\t700\t680\t720\t45\t42\t48")
        lines.append("LOW_1\t0\t1\t0\t2\t1\t1")
        for i in range(1, 31):
            base = 120 + i * 7
            lines.append(f"BG_{i:02d}\t{base}\t{base + 3}\t{base - 2}\t{base + 1}\t{base - 1}\t{base + 2}")

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            mpath = tdir / "manifest.json"
            cpath = tdir / "counts.tsv"
            outdir = tdir / "out"
            mpath.write_text(json.dumps(manifest), encoding="utf-8")
            cpath.write_text("\n".join(lines) + "\n", encoding="utf-8")

            r1 = de_engine.run_differential_expression(manifest, cpath)
            r2 = de_engine.run_differential_expression(manifest, cpath)
            self.assertEqual(r1, r2)
            self.assertEqual(r1["sig_up"], 2)
            self.assertEqual(r1["sig_down"], 1)
            self.assertEqual(r1["independent_filtered_count"], 1)
            by_id = {r["gene_id"]: r for r in r1["rows"]}
            self.assertIsNone(by_id["LOW_1"]["padj"])
            self.assertGreater(by_id["UP_1"]["log2FoldChange"], 3.0)
            self.assertLess(by_id["DOWN_1"]["log2FoldChange"], -3.0)

            rc = cli.main(["run-de", str(mpath), "--matrix", str(cpath), "--out", str(outdir), "--html"])
            self.assertEqual(rc, 0)
            self.assertTrue((outdir / "de_results.tsv").is_file())
            self.assertTrue((outdir / "de_summary.json").is_file())
            html = (outdir / "de_report.html").read_text(encoding="utf-8")
            self.assertIn('aria-label="Volcano plot"', html)
            self.assertIn('aria-label="MA plot"', html)
            self.assertNotIn("<script", html.lower())

    def test_privacy_gate_blocks_human_genome_marker_in_run_de(self):
        manifest = _manifest_3v3(
            synthetic=False,
            governance="public_non_human_geo",
            geo_accession="GSE123456",
        )
        with tempfile.TemporaryDirectory() as tmp:
            cpath = Path(tmp) / "counts.tsv"
            cpath.write_text(
                "gene_id\tcontrol_1\tcontrol_2\tcontrol_3\ttreated_1\ttreated_2\ttreated_3\n"
                "hg38_TP53\t50\t52\t48\t400\t410\t390\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                de_engine.run_differential_expression(manifest, cpath)
