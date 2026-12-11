"""Deterministic gene count-matrix QC audit using only the Python stdlib."""

import csv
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


def _read_matrix(matrix_path: str | Path, expected_ids: set[str]) -> tuple[list[str], dict[str, list[float]]]:
    path = Path(matrix_path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"count matrix must be an existing regular file: {path.name}")
    try:
        with path.open(encoding="utf-8-sig", newline="") as stream:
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
    lint_errors = privacy_lint.lint({"synthetic": True, "headers": list(fields), "genes": gene_ids})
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
    gene_ids, vectors = _read_matrix(matrix_path, expected_ids)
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
        corrs = []
        for peer in peers:
            r = _pearson(log_cpm[sid], log_cpm[peer])
            if r is not None:
                corrs.append(r)
        mean_corr = round(sum(corrs) / len(corrs), 4) if corrs else None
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
