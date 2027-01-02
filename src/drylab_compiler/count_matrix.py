"""Deterministic gene count-matrix QC audit using only the Python stdlib."""

import csv
import gzip
from html import escape
import math
from pathlib import Path

from . import privacy_lint, schema
from .compiler import _cell


DEFAULT_THRESHOLDS = {
    "min_library_size_warn": 10000.0,
    "min_library_size_fail": 1000.0,
    "max_zero_inflation_warn": 60.0,
    "max_zero_inflation_fail": 85.0,
    "max_top10_gene_warn": 40.0,
    "max_top10_gene_fail": 65.0,
    "min_within_corr_warn": 0.85,
    "min_within_corr_fail": 0.65,
}


def _merge_thresholds(overrides: dict | None) -> dict:
    merged = dict(DEFAULT_THRESHOLDS)
    if overrides is None:
        return merged
    if not isinstance(overrides, dict):
        raise ValueError("thresholds must be a dict")
    for key, value in overrides.items():
        if key not in DEFAULT_THRESHOLDS:
            raise ValueError(f"unknown threshold key: {key}")
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
            raise ValueError(f"threshold {key} must be a finite number")
        merged[key] = float(value)
    return merged


def _pearson(vec_a: list[float], vec_b: list[float]) -> float | None:
    n = len(vec_a)
    if n < 2:
        return None
    mean_a = sum(vec_a) / n
    mean_b = sum(vec_b) / n
    num = 0.0
    den_a = 0.0
    den_b = 0.0
    for a, b in zip(vec_a, vec_b):
        da = a - mean_a
        db = b - mean_b
        num += da * db
        den_a += da * da
        den_b += db * db
    if den_a <= 0.0 or den_b <= 0.0:
        return None
    corr = num / math.sqrt(den_a * den_b)
    return max(-1.0, min(1.0, corr))


def _governance_payload(manifest: dict, **extra) -> dict:
    payload = {"synthetic": manifest.get("synthetic")}
    for key in ("governance", "geo_accession", "organism"):
        if key in manifest:
            payload[key] = manifest[key]
    payload.update(extra)
    return payload


def _read_matrix(
    matrix_path: str | Path,
    expected_ids: set[str],
    manifest: dict | None = None,
) -> tuple[list[str], dict[str, list[float]]]:
    path = Path(matrix_path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"count matrix must be an existing regular file: {path.name}")
    try:
        opener = (
            gzip.open(path, "rt", encoding="utf-8-sig", newline="")
            if path.name.lower().endswith(".gz")
            else path.open(encoding="utf-8-sig", newline="")
        )
        with opener as stream:
            header_line = stream.readline()
            if not header_line:
                raise ValueError("count matrix is empty")
            stream.seek(0)
            delimiter = "\t" if "\t" in header_line else ","
            reader = csv.DictReader(stream, delimiter=delimiter, strict=True)
            fields = reader.fieldnames
            if not fields or any(not f.strip() for f in fields) or len(set(fields)) != len(fields):
                raise ValueError("count matrix has missing, empty, or duplicate headers")
            if "gene_id" not in fields:
                raise ValueError("count matrix must contain a 'gene_id' column")
            sample_cols = [col for col in fields if col != "gene_id"]
            if set(sample_cols) != expected_ids:
                missing = sorted(expected_ids - set(sample_cols))
                extra = sorted(set(sample_cols) - expected_ids)
                raise ValueError(
                    f"count matrix sample columns mismatch manifest (missing={missing}, extra={extra})"
                )
            gene_ids: list[str] = []
            seen_genes: set[str] = set()
            vectors: dict[str, list[float]] = {sid: [] for sid in sample_cols}
            for row_idx, row in enumerate(reader, start=2):
                if None in row or any(v is None for v in row.values()):
                    raise ValueError(f"row {row_idx}: field count does not match header")
                gid = row["gene_id"].strip()
                if not gid or gid in seen_genes:
                    raise ValueError(f"row {row_idx}: blank or duplicate gene_id")
                seen_genes.add(gid)
                gene_ids.append(gid)
                for sid in sample_cols:
                    raw = row[sid].strip()
                    try:
                        val = float(raw)
                    except ValueError as error:
                        raise ValueError(f"row {row_idx}, sample {sid}: non-numeric count") from error
                    if not math.isfinite(val) or val < 0.0:
                        raise ValueError(f"row {row_idx}, sample {sid}: count must be finite non-negative")
                    vectors[sid].append(val)
    except (OSError, UnicodeError, csv.Error) as error:
        raise ValueError(f"invalid count matrix {path.name}: {error}") from error
    if not gene_ids:
        raise ValueError("count matrix must contain at least one gene row")
    lint_target = (
        _governance_payload(manifest, headers=list(fields), genes=gene_ids)
        if manifest is not None
        else {"synthetic": True, "headers": list(fields), "genes": gene_ids}
    )
    lint_errors = privacy_lint.lint(lint_target)
    if lint_errors:
        raise ValueError("; ".join(lint_errors))
    return gene_ids, vectors


def audit_count_matrix(
    manifest: dict,
    matrix_path: str | Path,
    thresholds: dict | None = None,
) -> dict:
    """Audit a gene x sample count matrix against a validated manifest."""
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))
    cfg = _merge_thresholds(thresholds)
    expected_ids = {row["sample_id"] for row in manifest["samples"]}
    gene_ids, vectors = _read_matrix(matrix_path, expected_ids, manifest=manifest)
    num_genes = len(gene_ids)

    condition_by_sample = {row["sample_id"]: row["condition"] for row in manifest["design"]}
    log_cpm: dict[str, list[float]] = {}
    raw_stats: dict[str, dict] = {}
    for sid in sorted(expected_ids):
        counts = vectors[sid]
        lib_size = sum(counts)
        detected = sum(1 for c in counts if c > 0.0)
        expressed_ge10 = sum(1 for c in counts if c >= 10.0)
        zero_pct = ((num_genes - detected) / num_genes) * 100.0
        top10_sum = sum(sorted(counts, reverse=True)[:10])
        top10_pct = (top10_sum / lib_size * 100.0) if lib_size > 0.0 else 0.0
        if lib_size > 0.0:
            scale = 1_000_000.0 / lib_size
            log_cpm[sid] = [math.log2(c * scale + 1.0) for c in counts]
        else:
            log_cpm[sid] = [0.0] * num_genes
        raw_stats[sid] = {
            "library_size": round(lib_size, 4),
            "detected_genes": detected,
            "expressed_genes_ge10": expressed_ge10,
            "zero_inflation_pct": round(zero_pct, 4),
            "top10_gene_pct": round(top10_pct, 4),
        }

    all_reasons: set[str] = set()
    all_statuses: list[str] = []
    per_sample_metrics: list[dict] = []
    per_sample_findings: list[dict] = []

    for sid in sorted(expected_ids):
        cond = condition_by_sample[sid]
        peers = [other for other in sorted(expected_ids) if other != sid and condition_by_sample[other] == cond]
        other_group = [other for other in sorted(expected_ids) if other != sid and condition_by_sample[other] != cond]
        corrs = []
        for peer in peers:
            r = _pearson(log_cpm[sid], log_cpm[peer])
            if r is not None:
                corrs.append(r)
        mean_corr = round(sum(corrs) / len(corrs), 4) if corrs else None
        between_corrs = []
        for other in other_group:
            r = _pearson(log_cpm[sid], log_cpm[other])
            if r is not None:
                between_corrs.append(r)
        mean_between_corr = round(sum(between_corrs) / len(between_corrs), 4) if between_corrs else None
        st = raw_stats[sid]
        metric_row = {
            "sample_id": sid,
            "condition": cond,
            "library_size": st["library_size"],
            "detected_genes": st["detected_genes"],
            "expressed_genes_ge10": st["expressed_genes_ge10"],
            "zero_inflation_pct": st["zero_inflation_pct"],
            "top10_gene_pct": st["top10_gene_pct"],
            "within_condition_corr": mean_corr,
            "between_condition_corr": mean_between_corr,
        }
        per_sample_metrics.append(metric_row)

        issues: list[str] = []
        codes: list[str] = []

        if st["library_size"] < cfg["min_library_size_fail"]:
            issues.append("library_size:FAIL")
            codes.append("MATRIX_LOW_LIBRARY_SIZE")
            all_statuses.append("FAIL")
        elif st["library_size"] < cfg["min_library_size_warn"]:
            issues.append("library_size:WARN")
            codes.append("MATRIX_LOW_LIBRARY_SIZE")
            all_statuses.append("WARN")

        if st["zero_inflation_pct"] > cfg["max_zero_inflation_fail"]:
            issues.append("zero_inflation_pct:FAIL")
            codes.append("MATRIX_HIGH_ZERO_INFLATION")
            all_statuses.append("FAIL")
        elif st["zero_inflation_pct"] > cfg["max_zero_inflation_warn"]:
            issues.append("zero_inflation_pct:WARN")
            codes.append("MATRIX_HIGH_ZERO_INFLATION")
            all_statuses.append("WARN")

        if st["top10_gene_pct"] > cfg["max_top10_gene_fail"]:
            issues.append("top10_gene_pct:FAIL")
            codes.append("MATRIX_TOP_GENE_DOMINANCE")
            all_statuses.append("FAIL")
        elif st["top10_gene_pct"] > cfg["max_top10_gene_warn"]:
            issues.append("top10_gene_pct:WARN")
            codes.append("MATRIX_TOP_GENE_DOMINANCE")
            all_statuses.append("WARN")

        if mean_corr is not None:
            if mean_corr < cfg["min_within_corr_fail"]:
                issues.append("within_condition_corr:FAIL")
                codes.append("MATRIX_OUTLIER_CORR")
                all_statuses.append("FAIL")
            elif mean_corr < cfg["min_within_corr_warn"]:
                issues.append("within_condition_corr:WARN")
                codes.append("MATRIX_OUTLIER_CORR")
                all_statuses.append("WARN")

        if (
            mean_corr is not None
            and mean_between_corr is not None
            and (mean_between_corr - mean_corr) > 0.15
        ):
            issues.append("sample_swap:WARN")
            codes.append("MATRIX_POSSIBLE_SAMPLE_SWAP")
            all_statuses.append("WARN")

        if issues:
            all_reasons.update(codes)
            per_sample_findings.append({
                "sample_id": sid,
                "findings": sorted(issues),
                "reason_codes": sorted(set(codes)),
            })

    overall = "FAIL" if "FAIL" in all_statuses else ("WARN" if "WARN" in all_statuses else "PASS")
    return {
        "cohort_id": manifest["cohort_id"],
        "status": overall,
        "num_genes": num_genes,
        "reason_codes": sorted(all_reasons),
        "thresholds": cfg,
        "per_sample_metrics": per_sample_metrics,
        "per_sample_findings": per_sample_findings,
    }


def render_count_audit_markdown(report: dict) -> str:
    """Render deterministic Markdown report for a count matrix audit."""
    lines = [
        "# Count Matrix QC Audit",
        "",
        f"Cohort: {_cell(report['cohort_id'])}",
        f"Status: {_cell(report['status'])}",
        f"Genes: {report['num_genes']}",
        "Reason codes: " + (", ".join(map(_cell, report["reason_codes"])) or "none"),
        "",
        "## Per-Sample Metrics",
        "",
        "| Sample | Condition | Library Size | Detected Genes | Expressed (>=10) | Zero Inflation (%) | Top-10 Gene (%) | Within-Cond Corr |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in report["per_sample_metrics"]:
        corr = "n/a" if row["within_condition_corr"] is None else f"{row['within_condition_corr']:.4f}"
        cells = [
            _cell(row["sample_id"]),
            _cell(row["condition"]),
            f"{row['library_size']:.1f}",
            str(row["detected_genes"]),
            str(row["expressed_genes_ge10"]),
            f"{row['zero_inflation_pct']:.2f}",
            f"{row['top10_gene_pct']:.2f}",
            corr,
        ]
        lines.append("| " + " | ".join(cells) + " |")
    lines.extend(["", "## Sample Findings", ""])
    if not report["per_sample_findings"]:
        lines.append("None.")
    else:
        for item in report["per_sample_findings"]:
            lines.append(
                f"- {_cell(item['sample_id'])}: {', '.join(map(_cell, item['findings']))} "
                f"({', '.join(map(_cell, item['reason_codes']))})"
            )
    return "\n".join(lines) + "\n"


def render_count_audit_html(report: dict) -> str:
    """Render offline zero-JS HTML5 + inline SVG report for a count matrix audit."""
    e = lambda v: escape(str(v), quote=True)
    status = report["status"]
    css = status if status in ("PASS", "WARN", "FAIL") else ""
    metrics = report.get("per_sample_metrics", [])
    cfg = report.get("thresholds", {})

    max_lib = max([1.0, float(cfg.get("min_library_size_warn", 10000.0)) * 1.2] + [float(m["library_size"]) for m in metrics])
    svg_h = 40 + 36 * max(1, len(metrics))
    lib_svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 {svg_h}" role="img" aria-label="Library size">']
    for t_key, cls in (("min_library_size_warn", "#976600"), ("min_library_size_fail", "#ad2020")):
        tx = 220 + (float(cfg.get(t_key, 0.0)) / max_lib) * 480
        lib_svg.append(f'<line x1="{tx:.1f}" x2="{tx:.1f}" y1="10" y2="{svg_h - 10}" stroke="{cls}" stroke-dasharray="4 3"/>')
    for idx, m in enumerate(metrics):
        y = 28 + idx * 36
        w = (float(m["library_size"]) / max_lib) * 480
        full_lbl = f'{m["sample_id"]} ({m["condition"]})'
        short_lbl = full_lbl if len(full_lbl) <= 25 else full_lbl[:24] + "…"
        lib_svg.append(
            f'<text x="8" y="{y}" font-size="13" fill="#172b40"><title>{e(full_lbl)}</title>{e(short_lbl)}</text>'
            f'<rect x="220" y="{y - 14}" width="{w:.1f}" height="18" fill="#376fa3"/>'
            f'<text x="710" y="{y}" font-size="13" fill="#172b40">{e(int(m["library_size"]))}</text>'
        )
    lib_svg.append("</svg>")

    corr_svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 {svg_h}" role="img" aria-label="Within-condition correlation">']
    for t_key, cls in (("min_within_corr_warn", "#976600"), ("min_within_corr_fail", "#ad2020")):
        val = max(0.0, min(1.0, float(cfg.get(t_key, 0.0))))
        tx = 220 + val * 480
        corr_svg.append(f'<line x1="{tx:.1f}" x2="{tx:.1f}" y1="10" y2="{svg_h - 10}" stroke="{cls}" stroke-dasharray="4 3"/>')
    for idx, m in enumerate(metrics):
        y = 28 + idx * 36
        corr = m["within_condition_corr"]
        w = (max(0.0, float(corr)) * 480) if corr is not None else 0.0
        lbl = "n/a" if corr is None else f"{corr:.4f}"
        bar_col = "#ad2020" if (corr is not None and corr < float(cfg.get("min_within_corr_fail", 0.65))) else "#2f7d4d"
        corr_svg.append(
            f'<text x="8" y="{y}" font-size="13" fill="#172b40">{e(m["sample_id"])}</text>'
            f'<rect x="220" y="{y - 14}" width="{w:.1f}" height="18" fill="{bar_col}"/>'
            f'<text x="710" y="{y}" font-size="13" fill="#172b40">{e(lbl)}</text>'
        )
    corr_svg.append("</svg>")

    parts = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Drylab Count Matrix QC Report</title><style>",
        "body{font:16px system-ui,sans-serif;margin:2rem;color:#172b40;background:#f4f7fa}",
        "section{background:white;padding:1rem;margin:1rem 0;border:1px solid #ccd6e0}",
        "table{border-collapse:collapse;width:100%}th,td{border:1px solid #ccd6e0;padding:.45rem;text-align:left}",
        ".badge{font-weight:bold;padding:.2rem .4rem;border:2px solid currentColor}",
        ".PASS{color:#176536}.WARN{color:#805500}.FAIL{color:#ad2020}",
        "svg{width:100%;max-width:860px;height:auto;display:block}",
        "</style></head><body><header><h1>Count Matrix QC Audit</h1>",
        f"<section><h2>Cohort: {e(report['cohort_id'])}</h2>",
        f'<p>Status: <span class="badge {e(css)}">{e(status)}</span> | Genes: {e(report["num_genes"])}</p>',
        "<p>Reason codes: " + (", ".join(e(c) for c in report["reason_codes"]) or "none") + "</p>",
        "</section></header><main>",
        "<section><h2>Library Size (counts)</h2>" + "\n".join(lib_svg) + "</section>",
        "<section><h2>Within-Condition log2(CPM+1) Correlation</h2>" + "\n".join(corr_svg) + "</section>",
        "<section><h2>Per-Sample Metrics</h2><table><thead><tr>"
        "<th>Sample</th><th>Condition</th><th>Library Size</th><th>Detected</th>"
        "<th>Expressed (&ge;10)</th><th>Zero Inflation (%)</th><th>Top-10 (%)</th><th>Within-Cond Corr</th>"
        "</tr></thead><tbody>",
    ]
    for m in metrics:
        corr_str = "n/a" if m["within_condition_corr"] is None else f"{m['within_condition_corr']:.4f}"
        parts.append(
            f"<tr><td>{e(m['sample_id'])}</td><td>{e(m['condition'])}</td><td>{e(m['library_size'])}</td>"
            f"<td>{e(m['detected_genes'])}</td><td>{e(m['expressed_genes_ge10'])}</td>"
            f"<td>{e(m['zero_inflation_pct'])}</td><td>{e(m['top10_gene_pct'])}</td><td>{e(corr_str)}</td></tr>"
        )
    parts.append("</tbody></table></section></main></body></html>")
    return "\n".join(parts) + "\n"
