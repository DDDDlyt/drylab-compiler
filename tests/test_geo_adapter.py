"""Tests for v0.5 public non-human GEO governance and import-geo adapter."""

import contextlib
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest

from drylab_compiler import cli, privacy_lint, schema
from drylab_compiler.geo_adapter import import_geo_cohort, parse_series_matrix


def _write_gz(path: Path, text: str) -> Path:
    with gzip.open(path, "wt", encoding="utf-8", newline="\n") as stream:
        stream.write(text)
    return path


def _swu_series_matrix(organism: str = "Bombyx mori", accession: str = "GSE278402") -> str:
    return "\n".join([
        f'!Series_title\t"Antiviral NF-kB signaling in {organism}"',
        f'!Series_geo_accession\t"{accession}"',
        '!Sample_title\t"BmE cells, EGFP, Biol rep1"\t"BmE cells, EGFP, Biol rep2"\t"BmE cells, EGFP, Biol rep3"\t'
        '"BmE cells, Relact, Biol rep1"\t"BmE cells, Relact, Biol rep2"\t"BmE cells, Relact, Biol rep3"',
        '!Sample_geo_accession\t"GSM8545907"\t"GSM8545908"\t"GSM8545909"\t"GSM8545910"\t"GSM8545911"\t"GSM8545912"',
        "!Sample_organism_ch1\t" + "\t".join(f'"{organism}"' for _ in range(6)),
        '!Sample_characteristics_ch1\t"cell line: BmE cells"\t"cell line: BmE cells"\t"cell line: BmE cells"\t'
        '"cell line: BmE cells"\t"cell line: BmE cells"\t"cell line: BmE cells"',
        '!Sample_characteristics_ch1\t"treatment: EGFP_control"\t"treatment: EGFP_control"\t"treatment: EGFP_control"\t'
        '"treatment: BmRelish_active"\t"treatment: BmRelish_active"\t"treatment: BmRelish_active"',
        "!series_matrix_table_begin",
        '"ID_REF"\t"GSM8545907"\t"GSM8545908"\t"GSM8545909"\t"GSM8545910"\t"GSM8545911"\t"GSM8545912"',
        "!series_matrix_table_end",
        "",
    ])


def _swu_counts_tsv(float_mode: bool = False) -> str:
    header = "\t".join([
        "gene_id", "EGFP1", "EGFP2", "EGFP3", "Relact3", "Relact1", "Relact2",
        "EGFP", "Relact", "gene_name", "gene_biotype", "tf_family",
    ])
    rows = [header]
    for idx in range(1, 45):
        base_ctrl = 400000 + idx * 1500
        base_trt = 420000 + idx * 2100 if idx > 5 else 950000 + idx * 5000
        vals = [
            base_ctrl,
            base_ctrl + 1200,
            base_ctrl - 900,
            base_trt + 800,
            base_trt,
            base_trt - 600,
        ]
        if float_mode and idx == 1:
            rendered = ["0.22", "0.09", "0.42", "17.35", "18.25", "18.10"]
        else:
            rendered = [str(v) for v in vals]
        rows.append("\t".join([
            f"LOC{1001000 + idx}",
            *rendered,
            "400100.0",
            "420066.7",
            f"BmGene{idx}",
            "protein_coding",
            "RHD" if idx == 1 else "-",
        ]))
    return "\n".join(rows) + "\n"


def _swu_deg_tsv() -> str:
    rows = ["\t".join(["gene_id", "log2FoldChange", "pvalue", "padj", "gene_name"])]
    for idx in range(1, 45):
        if idx <= 6:
            lfc, pval, padj = f"{2.1 + idx * 0.2:.3f}", "1.0e-12", "2.0e-10"
        else:
            p = min(0.98, 0.06 + (idx % 10) * 0.09)
            lfc, pval, padj = f"{((idx % 5) - 2) * 0.15:.3f}", f"{p:.4f}", f"{min(0.99, p * 1.1):.4f}"
        rows.append("\t".join([f"LOC{1001000 + idx}", lfc, pval, padj, f"BmGene{idx}"]))
    return "\n".join(rows) + "\n"


class GeoGovernanceAndAdapterTests(unittest.TestCase):
    def run_cli(self, *argv: str) -> tuple[int, str]:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            code = cli.main(list(argv))
        return code, buf.getvalue()

    def test_swu_bombyx_mori_end_to_end_gz_and_determinism(self):
        with tempfile.TemporaryDirectory(prefix="geo_swu_") as tmp:
            root = Path(tmp)
            matrix_gz = _write_gz(root / "GSE278402_series_matrix.txt.gz", _swu_series_matrix())
            counts_gz = _write_gz(root / "GSE278402_gene_count.txt.gz", _swu_counts_tsv())
            deg_gz = _write_gz(root / "GSE278402_deg.txt.gz", _swu_deg_tsv())

            code1, out1 = self.run_cli(
                "import-geo",
                "--series-matrix", str(matrix_gz),
                "--counts", str(counts_gz),
                "--out", str(root / "imp1"),
                "--compile-out", str(root / "bundle1"),
                "--no-kb",
                "--fixed-timestamp", "2026-12-25T00:00:00Z",
                "--html",
            )
            self.assertEqual(code1, 0, out1)
            code2, out2 = self.run_cli(
                "import-geo",
                "--series-matrix", str(matrix_gz),
                "--counts", str(counts_gz),
                "--out", str(root / "imp2"),
                "--compile-out", str(root / "bundle2"),
                "--no-kb",
                "--fixed-timestamp", "2026-12-25T00:00:00Z",
                "--html",
            )
            self.assertEqual(code2, 0, out2)

            manifest = json.loads((root / "imp1" / "manifest.json").read_text(encoding="utf-8"))
            self.assertIs(manifest["synthetic"], False)
            self.assertEqual(manifest["governance"], "public_non_human_geo")
            self.assertEqual(manifest["geo_accession"], "GSE278402")
            self.assertEqual(manifest["organism"], "Bombyx mori")
            self.assertEqual(manifest["qc_source"], "derived_from_public_count_matrix")
            self.assertEqual(schema.validate(manifest), [])
            self.assertEqual(privacy_lint.lint(manifest), [])

            for fname in ("bundle.json", "precheck.json", "report.md", "report.html", "checksums.sha256"):
                self.assertEqual(
                    (root / "bundle1" / fname).read_bytes(),
                    (root / "bundle2" / fname).read_bytes(),
                )

            c_code, c_out = self.run_cli(
                "audit-counts",
                str(root / "imp1" / "manifest.json"),
                "--matrix", str(root / "imp1" / "counts.clean.tsv"),
                "--format", "html",
                "--out", str(root / "counts.html"),
            )
            self.assertEqual(c_code, 0, c_out)
            self.assertIn("<svg", (root / "counts.html").read_text(encoding="utf-8"))

            d_code, d_out = self.run_cli(
                "audit-de",
                str(root / "imp1" / "manifest.json"),
                "--de-table", str(deg_gz),
                "--format", "html",
                "--out", str(root / "volcano.html"),
            )
            self.assertEqual(d_code, 0, d_out)
            self.assertIn("<svg", (root / "volcano.html").read_text(encoding="utf-8"))

    def test_multi_batch_and_strain_prefix_columns(self):
        with tempfile.TemporaryDirectory(prefix="geo_batch_") as tmp:
            root = Path(tmp)
            matrix_txt = root / "GSE317076_series_matrix.txt"
            matrix_txt.write_text("\n".join([
                '!Series_geo_accession\t"GSE317076"',
                '!Sample_title\t"306_1_S92, silk gland_rep 1"\t"306_1_S93, silk gland_rep 2"\t'
                '"798_1_S95, silk gland_rep 1"\t"798_1_S96, silk gland_rep 2"',
                '!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"',
                '!Sample_organism_ch1\t"Bombyx mori"\t"Bombyx mori"\t"Bombyx mori"\t"Bombyx mori"',
                '!Sample_characteristics_ch1\t"treatment: Tri-molting"\t"treatment: Tri-molting"\t'
                '"treatment: Tetra-molting"\t"treatment: Tetra-molting"',
                '!Sample_characteristics_ch1\t"batch: Batch 1"\t"batch: Batch 2"\t"batch: Batch 1"\t"batch: Batch 2"',
            ]) + "\n", encoding="utf-8")
            counts_txt = root / "counts.tsv"
            counts_txt.write_text(
                "gene_id\t306_1\t306_2\t798_1\t798_2\t306\t798\tGO_id\n"
                "BGIBMGA0001\t1500\t1600\t3200\t3100\t1550.0\t3150.0\tGO:0001\n"
                "BGIBMGA0002\t2400\t2500\t1100\t1200\t2450.0\t1150.0\tGO:0002\n",
                encoding="utf-8",
            )
            parsed = parse_series_matrix(matrix_txt)
            self.assertEqual(parsed["geo_accession"], "GSE317076")
            manifest, clean_path = import_geo_cohort(matrix_txt, counts_txt, root / "out")
            self.assertEqual([d["batch"] for d in manifest["design"]], ["Batch_1", "Batch_2", "Batch_1", "Batch_2"])
            self.assertEqual([d["condition"] for d in manifest["design"]],
                             ["Tri-molting", "Tri-molting", "Tetra-molting", "Tetra-molting"])
            self.assertTrue(clean_path.exists())

    def test_float_fpkm_masquerading_as_raw_counts_rejected(self):
        with tempfile.TemporaryDirectory(prefix="geo_fpkm_") as tmp:
            root = Path(tmp)
            matrix_gz = _write_gz(root / "GSE239380_series_matrix.txt.gz", _swu_series_matrix(accession="GSE239380"))
            fpkm_gz = _write_gz(root / "GSE239380_raw_count.txt.gz", _swu_counts_tsv(float_mode=True))
            code, out = self.run_cli(
                "import-geo",
                "--series-matrix", str(matrix_gz),
                "--counts", str(fpkm_gz),
                "--out", str(root / "out"),
            )
            self.assertEqual(code, 2)
            self.assertIn("NON_INTEGER_COUNTS", out)

    def test_human_and_clinical_data_hard_blocked(self):
        with tempfile.TemporaryDirectory(prefix="geo_human_") as tmp:
            root = Path(tmp)
            human_matrix = _write_gz(
                root / "human_series_matrix.txt.gz",
                _swu_series_matrix(organism="Homo sapiens", accession="GSE999999"),
            )
            counts_gz = _write_gz(root / "counts.txt.gz", _swu_counts_tsv())
            code, out = self.run_cli(
                "import-geo",
                "--series-matrix", str(human_matrix),
                "--counts", str(counts_gz),
                "--out", str(root / "out"),
            )
            self.assertEqual(code, 2)
            self.assertTrue("organism" in out or "PRIVACY" in out)

        bad_manifest = {
            "cohort_id": "GSE12345",
            "organism": "Bombyx mori",
            "assay": "RNA-seq",
            "synthetic": False,
            "governance": "public_non_human_geo",
            "geo_accession": "GSE12345",
            "notes": "clinical patient 9606 sample",
            "design": [{"sample_id": "GSM1", "condition": "ctrl", "batch": "b1", "replicate": 1}],
            "samples": [{
                "sample_id": "GSM1", "rin": 8.0, "total_reads": 1000,
                "q30_pct": 90.0, "mapping_rate_pct": 85.0, "rrna_pct": 5.0,
                "duplication_pct": 10.0, "strandedness": "unknown",
            }],
        }
        self.assertTrue(any("PRIVACY_BLOCKED" in err for err in privacy_lint.lint(bad_manifest)))

    def test_invalid_accession_and_measured_qc_override(self):
        with tempfile.TemporaryDirectory(prefix="geo_qc_") as tmp:
            root = Path(tmp)
            bad_acc = _write_gz(root / "bad.txt.gz", _swu_series_matrix(accession="PRJNA12345"))
            counts_gz = _write_gz(root / "counts.txt.gz", _swu_counts_tsv())
            code, _ = self.run_cli(
                "import-geo",
                "--series-matrix", str(bad_acc),
                "--counts", str(counts_gz),
                "--out", str(root / "bad_out"),
            )
            self.assertEqual(code, 2)

            good_matrix = _write_gz(root / "good.txt.gz", _swu_series_matrix())
            qc_tsv = root / "qc.tsv"
            qc_tsv.write_text(
                "sample_id\trin\tq30_pct\tmapping_rate_pct\trrna_pct\tduplication_pct\tstrandedness\n"
                + "\n".join(
                    f"GSM85459{i:02d}\t9.1\t94.5\t91.2\t2.1\t11.0\treverse"
                    for i in range(7, 13)
                ) + "\n",
                encoding="utf-8",
            )
            manifest, _ = import_geo_cohort(good_matrix, counts_gz, root / "qc_out", qc_tsv=qc_tsv)
            self.assertEqual(manifest["qc_source"], "measured_qc_table")
            self.assertEqual(manifest["samples"][0]["rin"], 9.1)
            self.assertEqual(manifest["samples"][0]["strandedness"], "reverse")


if __name__ == "__main__":
    unittest.main()
