"""Deterministic DESeq2/edgeR differential expression QC and SVG volcano reporter."""

import csv
import gzip
from html import escape
import math
from pathlib import Path

from . import privacy_lint, schema
from .compiler import _cell


_GENE_COLS = ("gene_id", "gene", "symbol")
_LFC_COLS = ("log2FoldChange", "logFC")
_PVAL_COLS = ("pvalue", "PValue")
_PADJ_COLS = ("padj", "FDR")
_BASE_COLS = ("baseMean", "logCPM")


def _pick_col(fields: list[str], candidates: tuple[str, ...], required: bool = True) -> str | None:
    matches = [col for col in candidates if col in fields]
    if len(matches) > 1:
        raise ValueError(f"ambiguous DE table columns: {', '.join(matches)}")
    if not matches:
        if required:
            raise ValueError("missing required DE column: " + " / ".join(candidates))
        return None
    return matches[0]


def _parse_float(raw: str, label: str, allow_na: bool = False) -> float | None:
    text = raw.strip()
    if allow_na and (not text or text.upper() == "NA" or text.lower() == "nan"):
        return None
    try:
        val = float(text)
    except ValueError as error:
        raise ValueError(f"{label}: expected numeric value") from error
    if not math.isfinite(val):
        raise ValueError(f"{label}: value must be finite")
    return val


def audit_de_table(
    manifest: dict,
    de_table_path: str | Path,
    lfc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
) -> dict:
    """Audit a DESeq2/edgeR differential expression CSV/TSV table."""
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))
    if (
        isinstance(lfc_threshold, bool)
        or not isinstance(lfc_threshold, (int, float))
        or not math.isfinite(float(lfc_threshold))
        or float(lfc_threshold) < 0
    ):
        raise ValueError("lfc_threshold must be a finite number >= 0")
    if (
        isinstance(padj_threshold, bool)
        or not isinstance(padj_threshold, (int, float))
        or not math.isfinite(float(padj_threshold))
        or not (0.0 < float(padj_threshold) <= 1.0)
    ):
        raise ValueError("padj_threshold must be a finite number in (0, 1]")

    path = Path(de_table_path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"DE table must be an existing regular file: {path.name}")

    try:
        opener = (
            gzip.open(path, "rt", encoding="utf-8-sig", newline="")
            if path.name.lower().endswith(".gz")
            else path.open(encoding="utf-8-sig", newline="")
        )
        with opener as stream:
            header_line = stream.readline()
            if not header_line:
                raise ValueError("DE table is empty")
            stream.seek(0)
            delimiter = "\t" if "\t" in header_line else ","
            reader = csv.DictReader(stream, delimiter=delimiter, strict=True)
            fields = reader.fieldnames
            if not fields or any(not f.strip() for f in fields) or len(set(fields)) != len(fields):
                raise ValueError("DE table has missing, empty, or duplicate headers")

            gene_col = _pick_col(fields, _GENE_COLS, required=True)
            lfc_col = _pick_col(fields, _LFC_COLS, required=True)
            pval_col = _pick_col(fields, _PVAL_COLS, required=True)
            padj_col = _pick_col(fields, _PADJ_COLS, required=True)
            base_col = _pick_col(fields, _BASE_COLS, required=False)

            rows_parsed: list[dict] = []
            seen_genes: set[str] = set()
            gene_ids: list[str] = []
            for row_idx, row in enumerate(reader, start=2):
                if None in row or any(v is None for v in row.values()):
                    raise ValueError(f"row {row_idx}: field count does not match header")
                gid = row[gene_col].strip()
                if not gid or gid in seen_genes:
                    raise ValueError(f"row {row_idx}: blank or duplicate gene_id")
                seen_genes.add(gid)
                gene_ids.append(gid)

                lfc = _parse_float(row[lfc_col], f"row {row_idx} {lfc_col}", allow_na=True)
                pval = _parse_float(row[pval_col], f"row {row_idx} {pval_col}", allow_na=True)
                padj = _parse_float(row[padj_col], f"row {row_idx} {padj_col}", allow_na=True)
                base_val = (
                    _parse_float(row[base_col], f"row {row_idx} {base_col}", allow_na=True)
                    if base_col
                    else None
                )
                if pval is not None and (pval < 0.0 or pval > 1.0):
                    raise ValueError(f"row {row_idx} {pval_col}: must be in [0, 1]")
                if padj is not None and (padj < 0.0 or padj > 1.0):
                    raise ValueError(f"row {row_idx} {padj_col}: must be in [0, 1]")

                rows_parsed.append({
                    "gene_id": gid,
                    "lfc": lfc,
                    "pvalue": pval,
                    "padj": padj,
                    "base": base_val,
                })
    except (OSError, UnicodeError, csv.Error) as error:
        raise ValueError(f"invalid DE table {path.name}: {error}") from error

    if not rows_parsed:
        raise ValueError("DE table must contain at least one gene row")
    lint_payload = {"synthetic": manifest.get("synthetic"), "headers": list(fields), "genes": gene_ids}
    for key in ("governance", "geo_accession", "organism"):
        if key in manifest:
            lint_payload[key] = manifest[key]
    lint_errors = privacy_lint.lint(lint_payload)
    if lint_errors:
        raise ValueError("; ".join(lint_errors))

    total_genes = len(rows_parsed)
    na_padj_count = sum(1 for r in rows_parsed if r["padj"] is None)
    na_pvalue_count = sum(1 for r in rows_parsed if r["pvalue"] is None)
    na_lfc_count = sum(1 for r in rows_parsed if r["lfc"] is None)
    tested_genes = total_genes - na_padj_count
    na_padj_pct = round(na_padj_count / total_genes * 100.0, 4)

    sig_up_rows: list[dict] = []
    sig_down_rows: list[dict] = []
    bg_rows: list[dict] = []
    extreme_lfc_count = 0
    pval_low = 0
    pval_high = 0
    hist_counts = [0] * 10

    for row in rows_parsed:
        if row["lfc"] is not None and abs(row["lfc"]) > 15.0:
            extreme_lfc_count += 1
        pv = row["pvalue"]
        if pv is not None:
            if pv < 0.05:
                pval_low += 1
            if pv > 0.5:
                pval_high += 1
            bin_idx = min(9, int(pv * 10.0))
            hist_counts[bin_idx] += 1

        pa = row["padj"]
        if pa is not None and row["lfc"] is not None and pa < padj_threshold and row["lfc"] >= lfc_threshold:
            sig_up_rows.append(dict(row, direction="UP"))
        elif pa is not None and row["lfc"] is not None and pa < padj_threshold and row["lfc"] <= -lfc_threshold:
            sig_down_rows.append(dict(row, direction="DOWN"))
        else:
            bg_rows.append(dict(row, direction="NS"))

    sig_up = len(sig_up_rows)
    sig_down = len(sig_down_rows)
    sig_total = sig_up + sig_down
    sig_fraction_pct = round((sig_total / tested_genes * 100.0), 4) if tested_genes > 0 else 0.0
    imbalance_ratio = round(max(sig_up, sig_down) / sig_total, 4) if sig_total >= 20 else None

    flags: list[dict] = []
    reason_codes: set[str] = set()
    statuses: list[str] = []

    def _add_flag(code: str, severity: str, detail: str) -> None:
        reason_codes.add(code)
        statuses.append(severity)
        flags.append({"code": code, "severity": severity, "detail": detail})

    if na_padj_pct > 70.0:
        _add_flag("DE_HIGH_NA_PADJ", "FAIL", f"na_padj_pct={na_padj_pct:.2f}% (> 70%)")
    elif na_padj_pct > 35.0:
        _add_flag("DE_HIGH_NA_PADJ", "WARN", f"na_padj_pct={na_padj_pct:.2f}% (> 35%)")

    if extreme_lfc_count >= 10:
        _add_flag("DE_EXTREME_LFC_OUTLIERS", "FAIL", f"extreme_lfc_count={extreme_lfc_count} (>= 10 with |LFC| > 15)")
    elif extreme_lfc_count >= 1:
        _add_flag("DE_EXTREME_LFC_OUTLIERS", "WARN", f"extreme_lfc_count={extreme_lfc_count} (>= 1 with |LFC| > 15)")

    if imbalance_ratio is not None:
        if imbalance_ratio > 0.95:
            _add_flag("DE_SEVERE_DIRECTION_SKEW", "FAIL", f"up_down_imbalance_ratio={imbalance_ratio:.4f} (> 0.95)")
        elif imbalance_ratio > 0.85:
            _add_flag("DE_SEVERE_DIRECTION_SKEW", "WARN", f"up_down_imbalance_ratio={imbalance_ratio:.4f} (> 0.85)")

    if tested_genes > 0:
        if sig_fraction_pct > 80.0:
            _add_flag("DE_EXCESSIVE_SIGNIFICANT_FRACTION", "FAIL", f"sig_fraction_pct={sig_fraction_pct:.2f}% (> 80%)")
        elif sig_fraction_pct > 50.0:
            _add_flag("DE_EXCESSIVE_SIGNIFICANT_FRACTION", "WARN", f"sig_fraction_pct={sig_fraction_pct:.2f}% (> 50%)")

    if total_genes >= 100 and hist_counts[9] > 0 and hist_counts[9] > hist_counts[0] * 1.5:
        _add_flag(
            "DE_PVALUE_RIGHT_SKEW",
            "WARN",
            f"p_value_bin_0.9_1.0={hist_counts[9]} > 1.5 * bin_0.0_0.1={hist_counts[0]}",
        )

    overall = "FAIL" if "FAIL" in statuses else ("WARN" if "WARN" in statuses else "PASS")

    sig_sorted = sorted(
        sig_up_rows + sig_down_rows,
        key=lambda r: (r["padj"], -abs(r["lfc"]), r["gene_id"]),
    )
    bg_sorted = sorted(bg_rows, key=lambda r: r["gene_id"])
    volcano_sig = sig_sorted[:120]
    bg_quota = max(0, 200 - len(volcano_sig))
    if len(bg_sorted) <= bg_quota:
        volcano_bg = bg_sorted
    elif bg_quota == 0:
        volcano_bg = []
    else:
        step = len(bg_sorted) / bg_quota
        volcano_bg = [bg_sorted[int(i * step)] for i in range(bg_quota)]

    def _point(r: dict) -> dict:
        p_for_log = r["padj"] if r["padj"] is not None else r["pvalue"]
        neg_log10 = round(-math.log10(max(p_for_log, 1e-300)), 4) if p_for_log is not None else 0.0
        return {
            "gene_id": r["gene_id"],
            "lfc": round(r["lfc"], 4) if r["lfc"] is not None else 0.0,
            "pvalue": r["pvalue"],
            "padj": r["padj"],
            "neg_log10_padj": neg_log10,
            "direction": r["direction"],
        }

    volcano_points = sorted((_point(r) for r in (volcano_sig + volcano_bg)), key=lambda p: p["gene_id"])
    ma_points = sorted(
        (
            {
                "gene_id": r["gene_id"],
                "base_mean": round(r["base"], 4),
                "log10_base_mean": round(math.log10(max(0.0, r["base"]) + 1.0), 4),
                "lfc": round(r["lfc"], 4) if r["lfc"] is not None else 0.0,
                "padj": r["padj"],
                "direction": r["direction"],
            }
            for r in (volcano_sig + volcano_bg)
            if r.get("base") is not None
        ),
        key=lambda p: p["gene_id"],
    )
    top_significant = [_point(r) for r in sig_sorted[:15]]

    histogram = [
        {"bin": f"{i / 10:.1f}-{(i + 1) / 10:.1f}", "count": hist_counts[i]}
        for i in range(10)
    ]

    return {
        "cohort_id": manifest["cohort_id"],
        "status": overall,
        "lfc_threshold": float(lfc_threshold),
        "padj_threshold": float(padj_threshold),
        "total_genes": total_genes,
        "tested_genes": tested_genes,
        "na_padj_count": na_padj_count,
        "na_pvalue_count": na_pvalue_count,
        "na_lfc_count": na_lfc_count,
        "na_padj_pct": na_padj_pct,
        "sig_up": sig_up,
        "sig_down": sig_down,
        "sig_total": sig_total,
        "sig_fraction_pct": sig_fraction_pct,
        "extreme_lfc_count": extreme_lfc_count,
        "pvalue_low_bin_pct": round(pval_low / total_genes * 100.0, 4),
        "pvalue_high_bin_pct": round(pval_high / total_genes * 100.0, 4),
        "up_down_imbalance_ratio": imbalance_ratio,
        "reason_codes": sorted(reason_codes),
        "flags": sorted(flags, key=lambda f: f["code"]),
        "pvalue_histogram": histogram,
        "top_significant": top_significant,
        "volcano_points": volcano_points,
        "ma_points": ma_points,
    }


def render_de_audit_markdown(report: dict) -> str:
    """Render deterministic Markdown summary for a DE table QC audit."""
    imbalance = "n/a" if report["up_down_imbalance_ratio"] is None else f"{report['up_down_imbalance_ratio']:.4f}"
    lines = [
        "# Differential Expression QC Audit",
        "",
        f"Cohort: {_cell(report['cohort_id'])}",
        f"Status: {_cell(report['status'])}",
        f"Thresholds: |LFC| >= {report['lfc_threshold']}, padj < {report['padj_threshold']}",
        "Reason codes: " + (", ".join(map(_cell, report["reason_codes"])) or "none"),
        "",
        "## Summary Metrics",
        "",
        "| Metric | Value |",
        "| --- | ---: |",
        f"| Total genes | {report['total_genes']} |",
        f"| Tested genes (non-NA padj) | {report['tested_genes']} |",
        f"| NA padj (%) | {report['na_padj_pct']:.2f}% |",
        f"| Significant UP | {report['sig_up']} |",
        f"| Significant DOWN | {report['sig_down']} |",
        f"| Significant total (%) | {report['sig_total']} ({report['sig_fraction_pct']:.2f}%) |",
        f"| Extreme LFC (|LFC| > 15) | {report['extreme_lfc_count']} |",
        f"| Up/Down imbalance ratio | {imbalance} |",
        "",
        "## Top Significant Genes",
        "",
    ]
    if not report["top_significant"]:
        lines.append("None.")
    else:
        lines.extend([
            "| Gene ID | Direction | log2FoldChange | padj | -log10(padj) |",
            "| --- | --- | ---: | ---: | ---: |",
        ])
        for row in report["top_significant"]:
            padj_str = "NA" if row["padj"] is None else f"{row['padj']:.3e}"
            lines.append(
                f"| {_cell(row['gene_id'])} | {_cell(row['direction'])} | "
                f"{row['lfc']:.3f} | {padj_str} | {row['neg_log10_padj']:.2f} |"
            )
    return "\n".join(lines) + "\n"


def render_de_audit_html(report: dict) -> str:
    """Render offline, zero-JS HTML5 + inline SVG volcano & p-value histogram report."""
    e = lambda v: escape(str(v), quote=True)
    status = report["status"]
    css = status if status in ("PASS", "WARN", "FAIL") else ""

    pts = report.get("volcano_points", [])
    max_x = max([5.0] + [min(20.0, abs(p["lfc"])) for p in pts])
    max_y = max([4.0] + [min(30.0, p["neg_log10_padj"]) for p in pts])
    lfc_t = report["lfc_threshold"]
    padj_y = -math.log10(max(report["padj_threshold"], 1e-300))

    vw, vh = 720, 380
    pad_l, pad_r, pad_t, pad_b = 60, 24, 24, 48
    plot_w = vw - pad_l - pad_r
    plot_h = vh - pad_t - pad_b

    def vx(lfc: float) -> float:
        clamped = max(-max_x, min(max_x, lfc))
        return pad_l + (clamped + max_x) / (2.0 * max_x) * plot_w

    def vy(nl10: float) -> float:
        clamped = max(0.0, min(max_y, nl10))
        return pad_t + plot_h - (clamped / max_y) * plot_h

    volcano_svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {vw} {vh}" role="img" aria-label="Volcano plot">',
        f'<rect x="{pad_l}" y="{pad_t}" width="{plot_w}" height="{plot_h}" fill="#fbfcfe" stroke="#ccd6e0"/>',
    ]
    if padj_y <= max_y:
        py_line = vy(padj_y)
        volcano_svg.append(
            f'<line x1="{pad_l}" x2="{pad_l + plot_w}" y1="{py_line:.1f}" y2="{py_line:.1f}" '
            f'stroke="#64748b" stroke-dasharray="5 4"/>'
        )
    for x_thresh in (-lfc_t, lfc_t):
        if abs(x_thresh) <= max_x:
            px_line = vx(x_thresh)
            volcano_svg.append(
                f'<line x1="{px_line:.1f}" x2="{px_line:.1f}" y1="{pad_t}" y2="{pad_t + plot_h}" '
                f'stroke="#64748b" stroke-dasharray="5 4"/>'
            )
    color_map = {"UP": "#b91c1c", "DOWN": "#1d4ed8", "NS": "#94a3b8"}
    for pt in pts:
        cx = vx(pt["lfc"])
        cy = vy(pt["neg_log10_padj"])
        col = color_map.get(pt["direction"], "#94a3b8")
        r_px = "3.4" if pt["direction"] != "NS" else "2.2"
        volcano_svg.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r_px}" fill="{col}" fill-opacity="0.82">'
            f'<title>{e(pt["gene_id"])}: LFC={e(pt["lfc"])}, padj={e(pt["padj"])}</title></circle>'
        )
    volcano_svg.append(
        f'<text x="{pad_l + plot_w / 2:.1f}" y="{vh - 10}" text-anchor="middle" font-size="13" fill="#172b40">'
        f'log2FoldChange (range ±{max_x:.1f})</text>'
    )
    volcano_svg.append(
        f'<text x="16" y="{pad_t + plot_h / 2:.1f}" transform="rotate(-90 16 {pad_t + plot_h / 2:.1f})" '
        f'text-anchor="middle" font-size="13" fill="#172b40">-log10(padj)</text>'
    )
    volcano_svg.append("</svg>")

    # Optional MA-plot SVG when baseMean / logCPM values are present.
    ma_pts = report.get("ma_points") or []
    ma_section = ""
    if ma_pts:
        mxs = [p["log10_base_mean"] for p in ma_pts]
        mys = [max(-20.0, min(20.0, p["lfc"])) for p in ma_pts]
        ma_xmax = max([1.0] + mxs)
        ma_ymax = max([4.0] + [abs(y) for y in mys])

        def mx(val: float) -> float:
            return pad_l + (max(0.0, min(ma_xmax, val)) / ma_xmax) * plot_w

        def my(val: float) -> float:
            return pad_t + plot_h - (max(-ma_ymax, min(ma_ymax, val)) + ma_ymax) / (2.0 * ma_ymax) * plot_h

        ma_svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {vw} {vh}" role="img" aria-label="MA plot">',
            f'<rect x="{pad_l}" y="{pad_t}" width="{plot_w}" height="{plot_h}" fill="#fbfcfe" stroke="#ccd6e0"/>',
            f'<line x1="{pad_l}" x2="{pad_l + plot_w}" y1="{my(0.0):.1f}" y2="{my(0.0):.1f}" stroke="#475569" stroke-width="1"/>',
        ]
        for y_thresh in (-lfc_t, lfc_t):
            if abs(y_thresh) <= ma_ymax:
                ma_svg.append(
                    f'<line x1="{pad_l}" x2="{pad_l + plot_w}" y1="{my(y_thresh):.1f}" y2="{my(y_thresh):.1f}" '
                    f'stroke="#64748b" stroke-dasharray="5 4"/>'
                )
        for pt in ma_pts:
            cx = mx(pt["log10_base_mean"])
            cy = my(pt["lfc"])
            col = color_map.get(pt["direction"], "#94a3b8")
            r_px = "3.4" if pt["direction"] != "NS" else "2.2"
            ma_svg.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r_px}" fill="{col}" fill-opacity="0.82">'
                f'<title>{e(pt["gene_id"])}: baseMean={e(pt["base_mean"])}, LFC={e(pt["lfc"])}, padj={e(pt["padj"])}</title></circle>'
            )
        ma_svg.append(
            f'<text x="{pad_l + plot_w / 2:.1f}" y="{vh - 10}" text-anchor="middle" font-size="13" fill="#172b40">'
            f'log10(baseMean + 1)</text>'
        )
        ma_svg.append(
            f'<text x="16" y="{pad_t + plot_h / 2:.1f}" transform="rotate(-90 16 {pad_t + plot_h / 2:.1f})" '
            f'text-anchor="middle" font-size="13" fill="#172b40">log2FoldChange</text>'
        )
        ma_svg.append("</svg>")
        ma_section = "<section><h2>MA Plot (UP=red, DOWN=blue, NS=gray)</h2>" + "\n".join(ma_svg) + "</section>"

    hist = report.get("pvalue_histogram", [])
    max_bin = max([1] + [b["count"] for b in hist])
    hw, hh = 720, 220
    h_plot_h = hh - 56
    bar_w = (hw - 80) / max(1, len(hist))
    hist_svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {hw} {hh}" role="img" aria-label="P-value histogram">',
    ]
    for i, b in enumerate(hist):
        bx = 50 + i * bar_w + 4
        bh = (b["count"] / max_bin) * h_plot_h
        by = 18 + h_plot_h - bh
        hist_svg.append(
            f'<rect x="{bx:.1f}" y="{by:.1f}" width="{max(4.0, bar_w - 8):.1f}" height="{bh:.1f}" fill="#376fa3"/>'
        )
        hist_svg.append(
            f'<text x="{bx + (bar_w - 8) / 2:.1f}" y="{hh - 14}" text-anchor="middle" font-size="11" fill="#172b40">{e(b["bin"])}</text>'
        )
        hist_svg.append(
            f'<text x="{bx + (bar_w - 8) / 2:.1f}" y="{max(12.0, by - 4):.1f}" text-anchor="middle" font-size="11" fill="#172b40">{e(b["count"])}</text>'
        )
    hist_svg.append("</svg>")

    parts = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Drylab DE QC & Volcano Report</title><style>",
        "body{font:16px system-ui,sans-serif;margin:2rem;color:#172b40;background:#f4f7fa}",
        "section{background:white;padding:1rem;margin:1rem 0;border:1px solid #ccd6e0}",
        "table{border-collapse:collapse;width:100%}th,td{border:1px solid #ccd6e0;padding:.45rem;text-align:left}",
        ".badge{font-weight:bold;padding:.2rem .4rem;border:2px solid currentColor}",
        ".PASS{color:#176536}.WARN{color:#805500}.FAIL{color:#ad2020}",
        "svg{width:100%;max-width:760px;height:auto;display:block}",
        "</style></head><body><header><h1>Differential Expression QC Report</h1>",
        f"<section><h2>Cohort: {e(report['cohort_id'])}</h2>",
        f'<p>Status: <span class="badge {e(css)}">{e(status)}</span> | '
        f"Total: {e(report['total_genes'])} | Tested: {e(report['tested_genes'])} | "
        f"UP: {e(report['sig_up'])} | DOWN: {e(report['sig_down'])} | NA padj: {e(report['na_padj_pct'])}%</p>",
        "<p>Reason codes: " + (", ".join(e(c) for c in report["reason_codes"]) or "none") + "</p>",
        "</section></header><main>",
        "<section><h2>Volcano Plot (UP=red, DOWN=blue, NS=gray)</h2>" + "\n".join(volcano_svg) + "</section>",
        ma_section,
        "<section><h2>Raw P-value Distribution (10 bins)</h2>" + "\n".join(hist_svg) + "</section>",
        "<section><h2>Top Significant Genes</h2>",
    ]
    if not report["top_significant"]:
        parts.append("<p>No significant genes passed thresholds.</p>")
    else:
        parts.append(
            "<table><thead><tr><th>Gene ID</th><th>Direction</th><th>log2FoldChange</th><th>padj</th><th>-log10(padj)</th></tr></thead><tbody>"
        )
        for row in report["top_significant"]:
            padj_str = "NA" if row["padj"] is None else f"{row['padj']:.3e}"
            parts.append(
                f"<tr><td>{e(row['gene_id'])}</td><td>{e(row['direction'])}</td>"
                f"<td>{e(row['lfc'])}</td><td>{e(padj_str)}</td><td>{e(row['neg_log10_padj'])}</td></tr>"
            )
        parts.append("</tbody></table>")
    parts.append("</section></main></body></html>")
    return "\n".join(parts) + "\n"
