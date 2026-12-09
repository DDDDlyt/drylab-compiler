"""Command-line validation, compilation, and synthetic demonstration."""

import argparse
import json
from pathlib import Path

from . import privacy_lint, schema
from .compiler import compile_manifest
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
    args = parser.parse_args(argv)
    try:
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
            ))
        _print(bundles[0] if len(bundles) == 1 else {"bundles": bundles})
        return 1 if any(b["status"] == "FAIL" for b in bundles) else 0
    except (ValueError, OSError, TypeError) as error:
        _print({"valid": False, "errors": [str(error)]})
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
