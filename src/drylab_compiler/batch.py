"""Multi-cohort deterministic batch compilation and summary reporting."""

import collections
import hashlib
from html import escape
import json
from pathlib import Path

from . import privacy_lint, schema
from .compiler import _cell, compile_manifest


_STATUS_RANK = {"FAIL": 0, "WARN": 1, "PASS": 2}


def _render_batch_html(summary: dict) -> str:
    e = lambda v: escape(str(v), quote=True)
    status = summary["overall_status"]
    parts = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Drylab Batch QC Summary</title><style>",
        "body{font:16px system-ui,sans-serif;margin:2rem;color:#172b40;background:#f4f7fa}",
        "section{background:white;padding:1rem;margin:1rem 0;border:1px solid #ccd6e0}",
        "table{border-collapse:collapse;width:100%}th,td{border:1px solid #ccd6e0;padding:.5rem;text-align:left}",
        ".badge{font-weight:bold;padding:.2rem .4rem;border:2px solid currentColor}",
        ".PASS{color:#176536}.WARN{color:#805500}.FAIL{color:#ad2020}",
        "</style></head><body><header><h1>Drylab Batch QC Summary</h1>",
        f'<section><p>Overall Status: <span class="badge {e(status)}">{e(status)}</span></p>',
        f"<p>Total Cohorts: {e(summary['total_cohorts'])} | "
        f"FAIL: {e(summary['status_counts']['FAIL'])} | "
        f"WARN: {e(summary['status_counts']['WARN'])} | "
        f"PASS: {e(summary['status_counts']['PASS'])}</p></section></header>",
        "<main><section><h2>Cohorts</h2><table><thead><tr>"
        "<th>Cohort ID</th><th>Status</th><th>Reason Codes</th><th>Bundle JSON SHA-256</th>"
        "</tr></thead><tbody>",
    ]
    for item in summary["cohorts"]:
        reasons = ", ".join(item["reason_codes"]) or "none"
        parts.append(
            f"<tr><td>{e(item['cohort_id'])}</td>"
            f'<td><span class="badge {e(item["status"])}">{e(item["status"])}</span></td>'
            f"<td>{e(reasons)}</td>"
            f"<td><code>{e(item['bundle_json_sha256'])}</code></td></tr>"
        )
    parts.append("</tbody></table></section><section><h2>Reason Code Tallies</h2>")
    if not summary["reason_code_tallies"]:
        parts.append("<p>None.</p>")
    else:
        parts.append("<ul>")
        for code, count in sorted(summary["reason_code_tallies"].items()):
            parts.append(f"<li><code>{e(code)}</code>: {e(count)}</li>")
        parts.append("</ul>")
    parts.append("</section></main></body></html>")
    return "\n".join(parts) + "\n"


def _render_batch_markdown(summary: dict) -> str:
    counts = summary["status_counts"]
    lines = [
        "# Drylab Batch QC Summary",
        "",
        f"Overall Status: {_cell(summary['overall_status'])}",
        f"Total Cohorts: {summary['total_cohorts']} (FAIL={counts['FAIL']}, WARN={counts['WARN']}, PASS={counts['PASS']})",
        "",
        "## Cohorts",
        "",
        "| Cohort ID | Status | Reason Codes | Bundle JSON SHA-256 |",
        "| --- | --- | --- | --- |",
    ]
    for item in summary["cohorts"]:
        reasons = ", ".join(map(_cell, item["reason_codes"])) or "none"
        lines.append(
            f"| {_cell(item['cohort_id'])} | {_cell(item['status'])} | {reasons} | "
            f"`{_cell(item['bundle_json_sha256'])}` |"
        )
    lines.extend(["", "## Reason Code Tallies", ""])
    if not summary["reason_code_tallies"]:
        lines.append("None.")
    else:
        for code, count in sorted(summary["reason_code_tallies"].items()):
            lines.append(f"- {_cell(code)}: {count}")
    return "\n".join(lines) + "\n"


def compile_batch(
    manifest_paths: list[str | Path],
    out_dir: str | Path,
    kb_client=None,
    fixed_timestamp: str | None = None,
    emit_html: bool = False,
) -> dict:
    """Compile multiple manifests into <out_dir>/<cohort_id>/ and write batch summaries."""
    if not manifest_paths:
        raise ValueError("batch requires at least one manifest file")

    loaded: list[tuple[str, dict]] = []
    seen_cohorts: set[str] = set()
    for raw_path in manifest_paths:
        path = Path(raw_path)
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"manifest must be an existing regular file: {path.name}")
        try:
            manifest = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise ValueError(f"invalid manifest JSON {path.name}: {error}") from error
        errors = privacy_lint.lint(manifest) + schema.validate(manifest)
        if errors:
            raise ValueError(f"{path.name}: " + "; ".join(sorted(set(errors))))
        cohort_id = manifest["cohort_id"]
        if cohort_id in seen_cohorts:
            raise ValueError(f"duplicate cohort_id in batch: {cohort_id}")
        seen_cohorts.add(cohort_id)
        loaded.append((cohort_id, manifest))

    root = Path(out_dir).expanduser().resolve()
    if root.is_symlink() or (root.exists() and not root.is_dir()):
        raise ValueError("batch output directory must be a regular directory")
    if root.exists() and any(root.iterdir()):
        raise ValueError(
            "batch output directory must be empty; use a fresh output directory to preserve existing reports"
        )
    root.mkdir(parents=True, exist_ok=True)

    status_counts = {"PASS": 0, "WARN": 0, "FAIL": 0}
    tallies: collections.Counter[str] = collections.Counter()
    cohorts_summary: list[dict] = []

    for cohort_id, manifest in sorted(loaded, key=lambda item: item[0]):
        cohort_dir = root / cohort_id
        bundle = compile_manifest(
            manifest,
            cohort_dir,
            kb_client=kb_client,
            fixed_timestamp=fixed_timestamp,
            emit_html=emit_html,
        )
        precheck_data = json.loads((cohort_dir / "precheck.json").read_text(encoding="utf-8"))
        bundle_sha = hashlib.sha256((cohort_dir / "bundle.json").read_bytes()).hexdigest()
        status = bundle["status"]
        status_counts[status] += 1
        reasons = sorted(set(precheck_data["reason_codes"]))
        for code in reasons:
            tallies[code] += 1
        cohorts_summary.append({
            "cohort_id": cohort_id,
            "status": status,
            "reason_codes": reasons,
            "bundle_dir": cohort_id,
            "bundle_json_sha256": bundle_sha,
            "files": bundle["files"],
        })

    cohorts_summary.sort(key=lambda item: (_STATUS_RANK[item["status"]], item["cohort_id"]))
    overall_status = (
        "FAIL" if status_counts["FAIL"] > 0 else (
            "WARN" if status_counts["WARN"] > 0 else "PASS"
        )
    )
    summary = {
        "overall_status": overall_status,
        "total_cohorts": len(cohorts_summary),
        "status_counts": status_counts,
        "reason_code_tallies": dict(sorted(tallies.items())),
        "cohorts": cohorts_summary,
    }

    with (root / "batch_summary.json").open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=False) + "\n")
    with (root / "batch_summary.md").open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(_render_batch_markdown(summary))
    if emit_html:
        with (root / "batch_summary.html").open("w", encoding="utf-8", newline="\n") as stream:
            stream.write(_render_batch_html(summary))
    return summary
