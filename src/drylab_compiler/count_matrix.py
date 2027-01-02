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


def _jacobi_eigen(matrix: list[list[float]], max_iter: int = 100, tol: float = 1e-12) -> tuple[list[float], list[list[float]]]:
    """Symmetric eigendecomposition via cyclic Jacobi rotations (pure stdlib, deterministic)."""
    n = len(matrix)
    if n == 0:
        return [], []
    a = [list(row) for row in matrix]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]

    for _ in range(max_iter):
        # Find largest strictly upper-triangular off-diagonal entry (deterministic tie-break).
        p, q, max_val = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                val = abs(a[i][j])
                if val > max_val:
                    max_val = val
                    p, q = i, j
        if n < 2 or max_val <= tol:
            break
        app = a[p][p]
        aqq = a[q][q]
        apq = a[p][q]
        if abs(app - aqq) <= tol:
            theta = math.pi / 4.0 if apq >= 0.0 else -math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c = math.cos(theta)
        s = math.sin(theta)

        for i in range(n):
            if i != p and i != q:
                aip = a[i][p]
                aiq = a[i][q]
                a[i][p] = a[p][i] = c * aip - s * aiq
                a[i][q] = a[q][i] = s * aip + c * aiq
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0

        for i in range(n):
            vip = v[i][p]
            viq = v[i][q]
            v[i][p] = c * vip - s * viq
            v[i][q] = s * vip + c * viq

    order = sorted(range(n), key=lambda idx: (-a[idx][idx], idx))
    evals = [max(0.0, a[idx][idx]) for idx in order]
    evecs: list[list[float]] = []
    for idx in order:
        col = [v[row][idx] for row in range(n)]
        # Canonical sign: first entry exceeding 1e-12 must be positive.
        for val in col:
            if abs(val) > 1e-12:
                if val < 0.0:
                    col = [-x for x in col]
                break
        evecs.append(col)
    return evals, evecs


def _compute_pca(
    sample_ids: list[str],
    log_cpm: dict[str, list[float]],
    condition_by_sample: dict[str, str],
    max_genes: int = 500,
) -> dict:
    """Compute deterministic 2D PCA over top-variance log2(CPM+1) genes via sample Gram matrix."""
    n = len(sample_ids)
    if n < 2:
        return {
            "pc1_var_pct": 0.0,
            "pc2_var_pct": 0.0,
            "points": [
                {"sample_id": sid, "condition": condition_by_sample[sid], "pc1": 0.0, "pc2": 0.0}
                for sid in sample_ids
            ],
        }
    num_genes = len(log_cpm[sample_ids[0]])
    if num_genes == 0:
        return {"pc1_var_pct": 0.0, "pc2_var_pct": 0.0, "points": []}

    # Select up to max_genes highest-variance genes (deterministic tie-break by index).
    gene_vars: list[tuple[float, int]] = []
    for g in range(num_genes):
        vals = [log_cpm[sid][g] for sid in sample_ids]
        mean = sum(vals) / n
        var = sum((x - mean) * (x - mean) for x in vals)
        gene_vars.append((var, g))
    gene_vars.sort(key=lambda item: (-item[0], item[1]))
    chosen = [g for var, g in gene_vars[:max_genes] if var > 0.0]

    if not chosen:
        return {
            "pc1_var_pct": 0.0,
            "pc2_var_pct": 0.0,
            "points": [
                {"sample_id": sid, "condition": condition_by_sample[sid], "pc1": 0.0, "pc2": 0.0}
                for sid in sample_ids
            ],
        }

    # Build sample Gram matrix G = X_c X_c^T where each gene is mean-centered across samples.
    gram = [[0.0] * n for _ in range(n)]
    for g in chosen:
        vals = [log_cpm[sid][g] for sid in sample_ids]
        mean = sum(vals) / n
        centered = [x - mean for x in vals]
        for i in range(n):
            ci = centered[i]
            if ci == 0.0:
                continue
            for j in range(i, n):
                prod = ci * centered[j]
                gram[i][j] += prod
                if i != j:
                    gram[j][i] += prod

    evals, evecs = _jacobi_eigen(gram)
    total_var = sum(evals)
    if total_var <= 0.0:
        return {
            "pc1_var_pct": 0.0,
            "pc2_var_pct": 0.0,
            "points": [
                {"sample_id": sid, "condition": condition_by_sample[sid], "pc1": 0.0, "pc2": 0.0}
                for sid in sample_ids
            ],
        }

    pc1_var_pct = round(evals[0] / total_var * 100.0, 2)
    pc2_var_pct = round((evals[1] / total_var * 100.0) if len(evals) > 1 else 0.0, 2)
    s1 = math.sqrt(evals[0])
    s2 = math.sqrt(evals[1]) if len(evals) > 1 else 0.0
    v1 = evecs[0]
    v2 = evecs[1] if len(evecs) > 1 else [0.0] * n

    points = [
        {
            "sample_id": sample_ids[i],
            "condition": condition_by_sample[sample_ids[i]],
            "pc1": round(v1[i] * s1, 4),
            "pc2": round(v2[i] * s2, 4),
        }
        for i in range(n)
    ]
    return {
        "pc1_var_pct": pc1_var_pct,
        "pc2_var_pct": pc2_var_pct,
        "num_genes_used": len(chosen),
        "points": points,
    }


def _compute_correlation_matrix(sample_ids: list[str], log_cpm: dict[str, list[float]]) -> dict:
    """Compute symmetric pairwise log2(CPM+1) Pearson correlation matrix."""
    n = len(sample_ids)
    matrix: list[list[float | None]] = [[None] * n for _ in range(n)]
    for i in range(n):
        matrix[i][i] = 1.0
        for j in range(i + 1, n):
            r = _pearson(log_cpm[sample_ids[i]], log_cpm[sample_ids[j]])
            rounded = round(r, 4) if r is not None else None
            matrix[i][j] = rounded
            matrix[j][i] = rounded
    return {"samples": list(sample_ids), "matrix": matrix}


def _corr_heat_color(val: float | None) -> str:
    """Map correlation r in [0, 1] to a clean light-slate -> deep-teal color scale."""
    if val is None:
        return "#e2e8f0"
    t = max(0.0, min(1.0, (val - 0.5) / 0.5))
    # Linear RGB blend from #eef4f8 (238,244,248) -> #0f766e (15,118,110)
    r = int(round(238 + (15 - 238) * t))
    g = int(round(244 + (118 - 244) * t))
    b = int(round(248 + (110 - 248) * t))
    return f"#{r:02x}{g:02x}{b:02x}"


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

    sorted_ids = sorted(expected_ids)
    overall = "FAIL" if "FAIL" in all_statuses else ("WARN" if "WARN" in all_statuses else "PASS")
    pca = _compute_pca(sorted_ids, log_cpm, condition_by_sample)
    correlation_matrix = _compute_correlation_matrix(sorted_ids, log_cpm)
    return {
        "cohort_id": manifest["cohort_id"],
        "status": overall,
        "num_genes": num_genes,
        "reason_codes": sorted(all_reasons),
        "thresholds": cfg,
        "per_sample_metrics": per_sample_metrics,
        "per_sample_findings": per_sample_findings,
        "pca": pca,
        "correlation_matrix": correlation_matrix,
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
        tx = 256 + (float(cfg.get(t_key, 0.0)) / max_lib) * 444
        lib_svg.append(f'<line x1="{tx:.1f}" x2="{tx:.1f}" y1="10" y2="{svg_h - 10}" stroke="{cls}" stroke-dasharray="4 3"/>')
    for idx, m in enumerate(metrics):
        y = 28 + idx * 36
        w = (float(m["library_size"]) / max_lib) * 444
        full_lbl = f'{m["sample_id"]} ({m["condition"]})'
        short_lbl = full_lbl if len(full_lbl) <= 32 else full_lbl[:31] + "…"
        lib_svg.append(
            f'<text x="8" y="{y}" font-size="13" fill="#172b40"><title>{e(full_lbl)}</title>{e(short_lbl)}</text>'
            f'<rect x="256" y="{y - 14}" width="{w:.1f}" height="18" fill="#376fa3"/>'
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

    # 2D PCA scatter plot SVG
    pca_data = report.get("pca") or {}
    pca_pts = pca_data.get("points") or []
    pca_section = ""
    if len(pca_pts) >= 2:
        palette = ("#0f766e", "#b45309", "#1d4ed8", "#b91c1c", "#6d28d9", "#374151")
        conds = sorted({p["condition"] for p in pca_pts})
        cond_color = {c: palette[i % len(palette)] for i, c in enumerate(conds)}
        pw, ph = 860, 400
        pl, pr, pt_pad, pb = 72, 180, 28, 52
        plot_w = pw - pl - pr
        plot_h = ph - pt_pad - pb
        xs = [p["pc1"] for p in pca_pts]
        ys = [p["pc2"] for p in pca_pts]
        x_span = max(xs) - min(xs)
        y_span = max(ys) - min(ys)
        x_pad = max(0.5, x_span * 0.16)
        y_pad = max(0.5, y_span * 0.16)
        xmin, xmax = min(xs) - x_pad, max(xs) + x_pad
        ymin, ymax = min(ys) - y_pad, max(ys) + y_pad

        def px(val: float) -> float:
            return pl + (val - xmin) / (xmax - xmin) * plot_w

        def py(val: float) -> float:
            return pt_pad + plot_h - (val - ymin) / (ymax - ymin) * plot_h

        pca_svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {pw} {ph}" role="img" aria-label="Sample PCA plot">',
            f'<rect x="{pl}" y="{pt_pad}" width="{plot_w}" height="{plot_h}" fill="#fbfcfe" stroke="#ccd6e0"/>',
        ]
        if xmin <= 0.0 <= xmax:
            zx = px(0.0)
            pca_svg.append(f'<line x1="{zx:.1f}" x2="{zx:.1f}" y1="{pt_pad}" y2="{pt_pad + plot_h}" stroke="#cbd5e1" stroke-dasharray="4 3"/>')
        if ymin <= 0.0 <= ymax:
            zy = py(0.0)
            pca_svg.append(f'<line x1="{pl}" x2="{pl + plot_w}" y1="{zy:.1f}" y2="{zy:.1f}" stroke="#cbd5e1" stroke-dasharray="4 3"/>')
        # Greedy deterministic collision-avoiding label placement so tight replicates stay legible.
        placed_boxes: list[tuple[float, float, float, float]] = []
        dot_boxes = [(px(r["pc1"]) - 7, py(r["pc2"]) - 7, px(r["pc1"]) + 7, py(r["pc2"]) + 7) for r in pca_pts]

        def _overlaps(a: tuple[float, float, float, float], b: tuple[float, float, float, float]) -> bool:
            return not (a[2] <= b[0] or a[0] >= b[2] or a[3] <= b[1] or a[1] >= b[3])

        # Draw circles first so labels always sit cleanly above dots.
        for pt_row in pca_pts:
            cx = px(pt_row["pc1"])
            cy = py(pt_row["pc2"])
            col = cond_color[pt_row["condition"]]
            pca_svg.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.5" fill="{col}" stroke="#ffffff" stroke-width="1.2">'
                f'<title>{e(pt_row["sample_id"])} ({e(pt_row["condition"])}): PC1={e(pt_row["pc1"])}, PC2={e(pt_row["pc2"])}</title></circle>'
            )

        for pt_row in pca_pts:
            cx = px(pt_row["pc1"])
            cy = py(pt_row["pc2"])
            sid_short = pt_row["sample_id"] if len(pt_row["sample_id"]) <= 14 else pt_row["sample_id"][:13] + "…"
            est_w = max(24.0, len(sid_short) * 6.8 + 4.0)
            est_h = 13.0
            candidates = [
                (8, -10, "start"), (8, 16, "start"), (-8, -10, "end"), (-8, 16, "end"),
                (0, -14, "middle"), (0, 22, "middle"),
                (10, -26, "start"), (10, 30, "start"), (-10, -26, "end"), (-10, 30, "end"),
                (10, -40, "start"), (10, 44, "start"), (-10, -40, "end"), (-10, 44, "end"),
                (0, -54, "middle"), (0, 58, "middle"),
                (10, -68, "start"), (10, 72, "start"), (-10, -68, "end"), (-10, 72, "end"),
            ]
            chosen = None
            for dx, dy, anchor in candidates:
                tx = cx + dx
                ty = max(pt_pad + 14, min(pt_pad + plot_h - 4, cy + dy))
                if anchor == "start":
                    x0, x1 = tx, tx + est_w
                elif anchor == "end":
                    x0, x1 = tx - est_w, tx
                else:
                    x0, x1 = tx - est_w / 2.0, tx + est_w / 2.0
                if x0 < pl + 3:
                    shift = (pl + 3) - x0
                    x0 += shift; x1 += shift; tx += shift
                elif x1 > pl + plot_w - 3:
                    shift = x1 - (pl + plot_w - 3)
                    x0 -= shift; x1 -= shift; tx -= shift
                box = (x0, ty - est_h + 2, x1, ty + 2)
                if not any(_overlaps(box, b) for b in placed_boxes) and not any(_overlaps(box, db) for db in dot_boxes):
                    chosen = (tx, ty, anchor, box)
                    break
            if chosen is None:
                # Fallback: pick candidate with least overlap area.
                best_score = None
                for dx, dy, anchor in candidates:
                    tx = cx + dx
                    ty = max(pt_pad + 14, min(pt_pad + plot_h - 4, cy + dy))
                    if anchor == "start":
                        x0, x1 = tx, tx + est_w
                    elif anchor == "end":
                        x0, x1 = tx - est_w, tx
                    else:
                        x0, x1 = tx - est_w / 2.0, tx + est_w / 2.0
                    box = (x0, ty - est_h + 2, x1, ty + 2)
                    area = 0.0
                    for b in placed_boxes + dot_boxes:
                        iw = max(0.0, min(box[2], b[2]) - max(box[0], b[0]))
                        ih = max(0.0, min(box[3], b[3]) - max(box[1], b[1]))
                        area += iw * ih
                    if best_score is None or area < best_score[0]:
                        best_score = (area, tx, ty, anchor, box)
                _, tx, ty, anchor, box = best_score
                chosen = (tx, ty, anchor, box)
            tx, ty, anchor, box = chosen
            placed_boxes.append(box)
            if math.hypot(tx - cx, ty - cy) > 18.0:
                pca_svg.append(
                    f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{(box[0] + box[2]) / 2.0:.1f}" y2="{ty - 4:.1f}" '
                    f'stroke="#94a3b8" stroke-width="0.8"/>'
                )
            pca_svg.append(
                f'<text x="{tx:.1f}" y="{ty:.1f}" text-anchor="{anchor}" font-size="10.5" fill="#172b40">{e(sid_short)}</text>'
            )
        # Legend on right side
        lx = pl + plot_w + 18
        pca_svg.append(f'<text x="{lx}" y="{pt_pad + 14}" font-size="12" font-weight="bold" fill="#172b40">Condition</text>')
        for i, cond in enumerate(conds):
            ly = pt_pad + 34 + i * 22
            c_short = cond if len(cond) <= 18 else cond[:17] + "…"
            pca_svg.append(
                f'<circle cx="{lx + 6}" cy="{ly - 4}" r="5" fill="{cond_color[cond]}"/>'
                f'<text x="{lx + 18}" y="{ly}" font-size="12" fill="#172b40"><title>{e(cond)}</title>{e(c_short)}</text>'
            )
        pca_svg.append(
            f'<text x="{pl + plot_w / 2:.1f}" y="{ph - 12}" text-anchor="middle" font-size="13" fill="#172b40">'
            f'PC1 ({e(pca_data.get("pc1_var_pct", 0.0))}% variance)</text>'
        )
        pca_svg.append(
            f'<text x="20" y="{pt_pad + plot_h / 2:.1f}" transform="rotate(-90 20 {pt_pad + plot_h / 2:.1f})" '
            f'text-anchor="middle" font-size="13" fill="#172b40">PC2 ({e(pca_data.get("pc2_var_pct", 0.0))}% variance)</text>'
        )
        pca_svg.append("</svg>")
        pca_section = f"<section><h2>Sample PCA (top-{e(pca_data.get('num_genes_used', 0))} variable genes, log2(CPM+1))</h2>" + "\n".join(pca_svg) + "</section>"

    # Sample correlation heatmap SVG
    cm = report.get("correlation_matrix") or {}
    cm_samples = cm.get("samples") or []
    cm_mat = cm.get("matrix") or []
    heat_section = ""
    if len(cm_samples) >= 2 and len(cm_mat) == len(cm_samples):
        n_s = len(cm_samples)
        cell = 44 if n_s <= 12 else (36 if n_s <= 16 else 24)
        lbl_pad = 120
        top_pad = 86
        hw = lbl_pad + n_s * cell + 92
        hh = top_pad + n_s * cell + 24
        heat_svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {hw} {hh}" role="img" aria-label="Sample correlation heatmap">',
        ]
        for i, sid in enumerate(cm_samples):
            short = sid if len(sid) <= 13 else sid[:12] + "…"
            cx = lbl_pad + i * cell + cell / 2
            heat_svg.append(
                f'<text x="{cx:.1f}" y="{top_pad - 10}" transform="rotate(-35 {cx:.1f} {top_pad - 10})" '
                f'text-anchor="start" font-size="11" fill="#172b40"><title>{e(sid)}</title>{e(short)}</text>'
            )
            ry = top_pad + i * cell + cell / 2 + 4
            heat_svg.append(
                f'<text x="{lbl_pad - 8}" y="{ry:.1f}" text-anchor="end" font-size="11" fill="#172b40">'
                f'<title>{e(sid)}</title>{e(short)}</text>'
            )
            for j in range(n_s):
                val = cm_mat[i][j]
                fill = _corr_heat_color(val)
                x = lbl_pad + j * cell
                y = top_pad + i * cell
                tip_val = "n/a" if val is None else f"{val:.4f}"
                heat_svg.append(
                    f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" fill="{fill}" stroke="#ffffff" stroke-width="1">'
                    f'<title>{e(cm_samples[i])} vs {e(cm_samples[j])}: r={e(tip_val)}</title></rect>'
                )
                if n_s <= 16 and val is not None:
                    txt_col = "#ffffff" if val >= 0.85 else "#172b40"
                    heat_svg.append(
                        f'<text x="{x + cell / 2:.1f}" y="{y + cell / 2 + 4:.1f}" text-anchor="middle" '
                        f'font-size="9.5" fill="{txt_col}">{val:.2f}</text>'
                    )
        heat_svg.append("</svg>")
        heat_section = "<section><h2>Sample Correlation Heatmap (log2(CPM+1) Pearson r)</h2>" + "\n".join(heat_svg) + "</section>"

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
        pca_section,
        heat_section,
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
