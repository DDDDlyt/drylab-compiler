"""Compile validated manifests into reproducible UTF-8 report bundles."""

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

from . import precheck, privacy_lint, schema, triage
from .html_report import render_html_report


def _json(value):
    """Serialize report JSON with stable keys and a trailing newline."""
    return json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False) + "\n"


def _cell(value):
    """Escape untrusted text for a Markdown table cell."""
    return str(value).replace("&", "&amp;").replace("<", "&lt;").replace(
        ">", "&gt;").replace("|", "&#124;").replace("\r", " ").replace(
        "\n", "<br>")


def compile_manifest(manifest: dict, out_dir: str | Path, kb_client=None,
                     fixed_timestamp: str | None = None, emit_html: bool = False) -> dict:
    """Write five bundle files and return bundle metadata.

    Fixed timestamps produce identical bytes for identical manifest and KB
    responses. Live knowledge-service changes may change triage evidence.
    """
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))
    cohort = manifest["cohort_id"]
    if not isinstance(out_dir, (str, Path)) or not str(out_dir).strip():
        raise ValueError("out_dir must be a non-empty path")
    if "\0" in str(out_dir):
        raise ValueError("out_dir must not contain null characters")
    try:
        destination = Path(out_dir).expanduser().resolve()
        if destination.exists() and not destination.is_dir():
            raise ValueError("out_dir must be a directory")
    except (OSError, RuntimeError, ValueError) as error:
        raise ValueError(f"invalid out_dir: {error}") from error
    timestamp = fixed_timestamp if fixed_timestamp is not None else (
        datetime.now(timezone.utc).isoformat())
    report = precheck.run(manifest)
    assessment = triage.run(report, kb=kb_client)
    lines = ["# Drylab precheck report", "",
             "Cohort: " + _cell(cohort), "",
             "Status: " + report["status"], "",
             "Generated at: " + _cell(timestamp), "", "## Checks", ""]
    for name, check in sorted(report["checks"].items()):
        lines.append(f"- {name}: {_cell(json.dumps(check, sort_keys=True))}")
    lines.extend(["", "## Triage", "",
                  "| Fact / evidence | Inference | Risk | Recommendation |",
                  "| --- | --- | --- | --- |"])
    for finding in assessment["findings"]:
        cells = [finding["fact"] + " (" + finding["evidence_id"] + ")",
                 finding["inference"], finding["risk"],
                 finding["action_recommendation"]]
        lines.append("| " + " | ".join(map(_cell, cells)) + " |")
    contents = {"precheck.json": _json(report),
                "triage.json": _json(assessment),
                "report.md": "\n".join(lines) + "\n"}
    if emit_html:
        html_input = dict(report, samples=manifest["samples"], design=manifest["design"])
        contents["report.html"] = render_html_report(html_input, assessment, timestamp)
    hashes = {name: hashlib.sha256(body.encode("utf-8")).hexdigest()
              for name, body in contents.items()}
    bundle = {"cohort_id": cohort, "status": report["status"],
              "generated_at": timestamp, "files": dict(hashes)}
    contents["bundle.json"] = _json(bundle)
    hashes["bundle.json"] = hashlib.sha256(
        contents["bundle.json"].encode("utf-8")).hexdigest()
    contents["checksums.sha256"] = "".join(
        f"{digest}  {name}\n" for name, digest in sorted(hashes.items()))
    optional = destination / "report.html"
    if not emit_html and (optional.exists() or optional.is_symlink()):
        raise ValueError("report.html already exists. Use a fresh output directory or request HTML.")
    for name in contents:
        target = destination / name
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise ValueError(f"output must be a regular file: {name}")
    destination.mkdir(parents=True, exist_ok=True)
    for name, body in contents.items():
        with (destination / name).open("w", encoding="utf-8", newline="\n") as file:
            file.write(body)
    return bundle
