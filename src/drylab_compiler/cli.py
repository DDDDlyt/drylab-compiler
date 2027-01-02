"""Command-line validation, compilation, and synthetic demonstration."""

import argparse
import json
import sys
from pathlib import Path

from . import privacy_lint, schema
from .adapters import import_nfcore_multiqc, import_star_fastqc_dir
from .batch import compile_batch
from .compiler import compile_manifest
from .count_matrix import audit_count_matrix, render_count_audit_html, render_count_audit_markdown
from .de_audit import audit_de_table, render_de_audit_html, render_de_audit_markdown
from .de_engine import run_differential_expression, write_de_tsv
from .diff import diff_bundles, render_diff_markdown
from .fixtures import PRESETS, generate_synthetic_fixture
from .geo_adapter import import_geo_cohort
from .triage import KBClient


def _demo_manifest():
    """Build a clean synthetic cohort requiring no bundled example files."""
    design, samples = [], []
    for condition in ("control", "treated"):
        for replicate in range(1, 4):
            sample_id = f"{condition}_{replicate}"
            design.append({"sample_id": sample_id, "condition": condition,
                           "batch": "batch_1", "replicate": replicate})
            samples.append({
                "sample_id": sample_id, "rin": 8.0, "total_reads": 25000000,
                "q30_pct": 92, "mapping_rate_pct": 90, "rrna_pct": 5,
                "duplication_pct": 20, "strandedness": "reverse",
            })
    return {"cohort_id": "synthetic_demo", "synthetic": True,
            "organism": "human", "assay": "RNA-seq",
            "design": design, "samples": samples}


def _print(value):
    """Print machine-readable output with stable JSON keys."""
    print(json.dumps(value, sort_keys=True, ensure_ascii=False))


def _demo_manifests():
    """Load bundled JSON examples in name order, or use synthetic data."""
    examples = Path(__file__).resolve().parents[2] / "examples"
    paths = sorted(
        path for path in examples.glob("*.json")
        if path.is_file() and not path.is_symlink()
        and not any(word in path.name.lower()
                    for word in ("secret", "credential", "token"))
    )
    if not paths:
        return [_demo_manifest()]
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths]


def main(argv=None):
    """Return 0 for valid/PASS/WARN, 1 for QC FAIL, or 2 for input errors."""
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="backslashreplace")
    parser = argparse.ArgumentParser(prog="drylab-compiler")
    commands = parser.add_subparsers(dest="command", required=True)
    validate = commands.add_parser("validate", help="Validate a manifest")
    validate.add_argument("manifest", type=Path)
    for name in ("run", "demo"):
        command = commands.add_parser(name)
        if name == "run":
            command.add_argument("manifest", type=Path)
            command.add_argument("--kb-url", default="http://127.0.0.1:8781")
        command.add_argument("--out", required=True)
        command.add_argument("--no-kb", action="store_true")
        command.add_argument("--fixed-timestamp")
        command.add_argument("--html", action="store_true")
    command = commands.add_parser("import-csv", help="Import synthetic nf-core/MultiQC tables")
    for name in ("samplesheet", "multiqc", "cohort-id", "out"):
        command.add_argument("--" + name, required=True)
    command.add_argument("--organism", default="Homo sapiens (synthetic)")
    command.add_argument("--assay", default="RNA-seq")
    command.add_argument("--compile-out")
    command.add_argument("--no-kb", action="store_true")
    command.add_argument("--fixed-timestamp")
    command.add_argument("--html", action="store_true")
    command = commands.add_parser("diff", help="Compare two compiled bundles")
    command.add_argument("bundle_dir_a")
    command.add_argument("bundle_dir_b")
    command.add_argument("--format", choices=("json", "md"), default="json")
    command.add_argument("--out", type=Path)
    command = commands.add_parser("audit-counts", help="Audit a synthetic gene count matrix")
    command.add_argument("manifest", type=Path)
    command.add_argument("--matrix", type=Path, required=True)
    command.add_argument("--format", choices=("json", "md", "html"), default="json")
    command.add_argument("--out", type=Path)
    command = commands.add_parser("audit-de", help="Audit a DESeq2/edgeR differential expression table")
    command.add_argument("manifest", type=Path)
    command.add_argument("--de-table", type=Path, required=True)
    command.add_argument("--lfc", type=float, default=1.0)
    command.add_argument("--padj", type=float, default=0.05)
    command.add_argument("--format", choices=("json", "md", "html"), default="json")
    command.add_argument("--out", type=Path)
    command = commands.add_parser(
        "run-de",
        help="Run pure-stdlib EB moderated t-test differential expression on raw counts",
    )
    command.add_argument("manifest", type=Path)
    command.add_argument("--matrix", type=Path, required=True)
    command.add_argument("--out", type=Path, required=True)
    command.add_argument("--control")
    command.add_argument("--treated")
    command.add_argument("--lfc", type=float, default=1.0)
    command.add_argument("--padj", type=float, default=0.05)
    command.add_argument("--min-basemean", type=float, default=5.0)
    command.add_argument("--html", action="store_true")
    command = commands.add_parser(
        "import-geo",
        help="Import a public non-human GEO Series Matrix and count matrix",
    )
    for name in ("series-matrix", "counts", "out"):
        command.add_argument("--" + name, required=True)
    command.add_argument("--cohort-id")
    command.add_argument("--condition-key")
    command.add_argument("--qc-tsv")
    command.add_argument("--compile-out")
    command.add_argument("--kb-url", default="http://127.0.0.1:8781")
    command.add_argument("--no-kb", action="store_true")
    command.add_argument("--fixed-timestamp")
    command.add_argument("--html", action="store_true")
    command = commands.add_parser("import-star", help="Import synthetic STAR Log.final.out directory")
    for name in ("samplesheet", "metrics-dir", "cohort-id", "out"):
        command.add_argument("--" + name, required=True)
    command.add_argument("--organism", default="Homo sapiens (synthetic)")
    command.add_argument("--assay", default="RNA-seq")
    command.add_argument("--compile-out")
    command.add_argument("--kb-url", default="http://127.0.0.1:8781")
    command.add_argument("--no-kb", action="store_true")
    command.add_argument("--fixed-timestamp")
    command.add_argument("--html", action="store_true")
    command = commands.add_parser("generate-fixture", help="Generate deterministic synthetic fixture")
    command.add_argument("--preset", choices=PRESETS, required=True)
    command.add_argument("--seed", type=int, required=True)
    command.add_argument("--out", required=True)
    command.add_argument("--num-genes", type=int, default=120)
    command = commands.add_parser("batch", help="Compile all synthetic manifests in a directory")
    command.add_argument("--in-dir", required=True)
    command.add_argument("--out", required=True)
    command.add_argument("--kb-url", default="http://127.0.0.1:8781")
    command.add_argument("--no-kb", action="store_true")
    command.add_argument("--fixed-timestamp")
    command.add_argument("--html", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "diff":
            difference = diff_bundles(args.bundle_dir_a, args.bundle_dir_b)
            body = (render_diff_markdown(difference) if args.format == "md" else
                    json.dumps(difference, sort_keys=True, indent=2, ensure_ascii=False) + "\n")
            if args.out:
                with args.out.open("x", encoding="utf-8", newline="\n") as stream:
                    stream.write(body)
            else:
                print(body, end="")
            return 0
        if args.command == "audit-counts":
            manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
            report = audit_count_matrix(manifest, args.matrix)
            if args.format == "md":
                body = render_count_audit_markdown(report)
            elif args.format == "html":
                body = render_count_audit_html(report)
            else:
                body = json.dumps(report, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
            if args.out:
                with args.out.open("w", encoding="utf-8", newline="\n") as stream:
                    stream.write(body)
            else:
                print(body, end="")
            return 1 if report["status"] == "FAIL" else 0
        if args.command == "audit-de":
            manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
            report = audit_de_table(
                manifest, args.de_table, lfc_threshold=args.lfc, padj_threshold=args.padj
            )
            if args.format == "md":
                body = render_de_audit_markdown(report)
            elif args.format == "html":
                body = render_de_audit_html(report)
            else:
                body = json.dumps(report, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
            if args.out:
                with args.out.open("w", encoding="utf-8", newline="\n") as stream:
                    stream.write(body)
            else:
                print(body, end="")
            return 1 if report["status"] == "FAIL" else 0
        if args.command == "run-de":
            manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
            res = run_differential_expression(
                manifest,
                args.matrix,
                control_condition=args.control,
                treated_condition=args.treated,
                min_basemean=args.min_basemean,
                lfc_threshold=args.lfc,
                padj_threshold=args.padj,
            )
            out_dir = Path(args.out)
            out_dir.mkdir(parents=True, exist_ok=True)
            de_tsv = write_de_tsv(res, out_dir / "de_results.tsv")
            summary = {k: v for k, v in res.items() if k != "rows"}
            summary["de_tsv"] = str(de_tsv)
            with (out_dir / "de_summary.json").open("w", encoding="utf-8", newline="\n") as stream:
                stream.write(json.dumps(summary, sort_keys=True, indent=2, ensure_ascii=False) + "\n")
            if args.html:
                audit_rep = audit_de_table(
                    manifest, de_tsv, lfc_threshold=args.lfc, padj_threshold=args.padj
                )
                de_html = out_dir / "de_report.html"
                with de_html.open("w", encoding="utf-8", newline="\n") as stream:
                    stream.write(render_de_audit_html(audit_rep))
                summary["de_html"] = str(de_html)
                summary["audit_status"] = audit_rep["status"]
            _print(summary)
            return 0
        if args.command == "import-geo":
            manifest, clean_counts_path = import_geo_cohort(
                args.series_matrix,
                args.counts,
                args.out,
                cohort_id=args.cohort_id,
                condition_key=args.condition_key,
                qc_tsv=args.qc_tsv,
            )
            destination = Path(args.out)
            manifest_path = destination / "manifest.json"
            if not args.compile_out:
                _print({
                    "manifest": str(manifest_path),
                    "counts": str(clean_counts_path),
                    "valid": True,
                })
                return 0
            kb = None if args.no_kb else KBClient(args.kb_url)
            bundle = compile_manifest(
                manifest,
                args.compile_out,
                kb_client=kb,
                fixed_timestamp=args.fixed_timestamp,
                emit_html=args.html,
            )
            _print(bundle)
            return 1 if bundle["status"] == "FAIL" else 0
        if args.command == "import-star":
            manifest = import_star_fastqc_dir(
                args.samplesheet, args.metrics_dir, args.cohort_id, args.organism, args.assay
            )
            destination = Path(args.out)
            destination.mkdir(parents=True, exist_ok=True)
            with (destination / "manifest.json").open("w", encoding="utf-8", newline="\n") as stream:
                stream.write(json.dumps(manifest, sort_keys=True, indent=2, ensure_ascii=False) + "\n")
            if not args.compile_out:
                _print({"manifest": str(destination / "manifest.json"), "valid": True})
                return 0
            kb = None if args.no_kb else KBClient(args.kb_url)
            bundle = compile_manifest(
                manifest,
                args.compile_out,
                kb_client=kb,
                fixed_timestamp=args.fixed_timestamp,
                emit_html=args.html,
            )
            _print(bundle)
            return 1 if bundle["status"] == "FAIL" else 0
        if args.command == "generate-fixture":
            result = generate_synthetic_fixture(
                args.preset, args.seed, args.out, num_genes=args.num_genes
            )
            _print(result)
            return 0
        if args.command == "batch":
            in_dir = Path(args.in_dir)
            if not in_dir.is_dir():
                raise ValueError("in-dir must be an existing directory")
            paths = sorted(p for p in in_dir.glob("*.json") if p.is_file() and not p.is_symlink())
            if not paths:
                raise ValueError("no manifest *.json files found in in-dir")
            kb = None if args.no_kb else KBClient(args.kb_url)
            summary = compile_batch(
                paths,
                args.out,
                kb_client=kb,
                fixed_timestamp=args.fixed_timestamp,
                emit_html=args.html,
            )
            _print(summary)
            return 1 if summary["overall_status"] == "FAIL" else 0
        if args.command == "import-csv":
            manifest = import_nfcore_multiqc(args.samplesheet, args.multiqc,
                                             args.cohort_id, args.organism, args.assay)
            destination = Path(args.out)
            destination.mkdir(parents=True, exist_ok=True)
            with (destination / "manifest.json").open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(json.dumps(manifest, sort_keys=True, indent=2, ensure_ascii=False) + "\n")
            if not args.compile_out:
                _print({"manifest": str(destination / "manifest.json"), "valid": True})
                return 0
            bundle = compile_manifest(manifest, args.compile_out,
                                      kb_client=None if args.no_kb else KBClient(),
                                      fixed_timestamp=args.fixed_timestamp, emit_html=args.html)
            _print(bundle)
            return 1 if bundle["status"] == "FAIL" else 0
        if args.command == "demo":
            manifests = _demo_manifests()
        else:
            manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
            manifests = [manifest]
        if args.command == "validate":
            errors = sorted(set(privacy_lint.lint(manifest)
                                + schema.validate(manifest)))
            _print({"valid": not errors, "errors": errors})
            return 2 if errors else 0
        kb = None if args.no_kb else KBClient(
            getattr(args, "kb_url", "http://127.0.0.1:8781"))
        bundles = []
        for index, manifest in enumerate(manifests, start=1):
            destination = (Path(args.out) / f"example_{index}"
                           if len(manifests) > 1 else args.out)
            bundles.append(compile_manifest(
                manifest, destination, kb_client=kb,
                fixed_timestamp=args.fixed_timestamp,
                emit_html=args.html,
            ))
        _print(bundles[0] if len(bundles) == 1 else {"bundles": bundles})
        return 1 if any(b["status"] == "FAIL" for b in bundles) else 0
    except (ValueError, OSError, TypeError) as error:
        _print({"valid": False, "errors": [str(error)]})
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
