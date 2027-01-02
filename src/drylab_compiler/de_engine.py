"""Pure-stdlib differential-expression engine (median-of-ratios + EB moderated t + BH FDR)."""

from __future__ import annotations

import csv
import math
import statistics
from pathlib import Path

from . import count_matrix, privacy_lint, schema

P_FLOOR = 1e-300


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for the regularized incomplete beta function (Numerical Recipes)."""
    max_iter = 300
    eps = 3.0e-14
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """Evaluate regularized incomplete beta I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log1p(-x)
    )
    bt = math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def student_t_two_sided_p(t: float, df: float) -> float:
    """Exact two-sided Student-t p-value clamped to [1e-300, 1.0]."""
    if df <= 0.0:
        raise ValueError("df must be positive")
    t_abs = abs(float(t))
    if not math.isfinite(t_abs):
        return P_FLOOR
    if t_abs == 0.0:
        return 1.0
    x = df / (df + t_abs * t_abs)
    if x <= 0.0:
        return P_FLOOR
    p = regularized_incomplete_beta(df / 2.0, 0.5, x)
    return max(P_FLOOR, min(1.0, p))


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    """Monotonic Benjamini-Hochberg FDR adjustment returning values in input order."""
    m = len(pvalues)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda idx: pvalues[idx])
    adjusted = [0.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        val = pvalues[idx] * m / rank
        if val < running:
            running = val
        adjusted[idx] = max(0.0, min(1.0, running))
    return adjusted


def compute_size_factors(
    sample_ids: list[str],
    vectors: dict[str, list[float]],
) -> tuple[dict[str, float], int]:
    """DESeq2-style median-of-ratios size factors; falls back to library-size ratios if sparse."""
    n_samples = len(sample_ids)
    if n_samples == 0:
        raise ValueError("at least one sample is required")
    num_genes = len(vectors[sample_ids[0]])
    ratios: dict[str, list[float]] = {sid: [] for sid in sample_ids}
    positive_genes = 0

    for g in range(num_genes):
        vals = [vectors[sid][g] for sid in sample_ids]
        if any(v <= 0.0 for v in vals):
            continue
        positive_genes += 1
        log_geom = sum(math.log(v) for v in vals) / n_samples
        geom = math.exp(log_geom)
        for sid, v in zip(sample_ids, vals):
            ratios[sid].append(v / geom)

    if positive_genes > 0:
        factors = {sid: statistics.median(ratios[sid]) for sid in sample_ids}
    else:
        libs = [sum(vectors[sid]) for sid in sample_ids]
        if any(lib <= 0.0 for lib in libs):
            raise ValueError("cannot normalize zero-count library without positive shared genes")
        geom_lib = math.exp(sum(math.log(lib) for lib in libs) / n_samples)
        factors = {sid: lib / geom_lib for sid, lib in zip(sample_ids, libs)}

    if any(not math.isfinite(f) or f <= 0.0 for f in factors.values()):
        raise ValueError("computed non-positive size factor")
    return factors, positive_genes


def _resolve_conditions(
    manifest: dict,
    control_condition: str | None,
    treated_condition: str | None,
) -> tuple[str, str, list[str], list[str]]:
    by_cond: dict[str, list[str]] = {}
    for row in manifest["design"]:
        by_cond.setdefault(row["condition"], []).append(row["sample_id"])
    for cond in by_cond:
        by_cond[cond].sort()

    if control_condition is None and treated_condition is None:
        if len(by_cond) != 2:
            raise ValueError(
                f"expected 2 conditions when --control/--treated omitted, found {sorted(by_cond)}"
            )
        conds = sorted(by_cond)
        if "control" in by_cond:
            ctrl = "control"
            trt = [c for c in conds if c != "control"][0]
        else:
            ctrl, trt = conds[0], conds[1]
    elif control_condition is None or treated_condition is None:
        raise ValueError("both control_condition and treated_condition must be provided together")
    else:
        ctrl, trt = control_condition, treated_condition
        if ctrl == trt:
            raise ValueError("control_condition and treated_condition must differ")
        if ctrl not in by_cond or trt not in by_cond:
            raise ValueError(
                f"condition not found in manifest design (available={sorted(by_cond)})"
            )

    ctrl_samples = by_cond[ctrl]
    trt_samples = by_cond[trt]
    if len(ctrl_samples) < 2 or len(trt_samples) < 2:
        raise ValueError("each condition requires at least 2 biological replicates for run-de")
    return ctrl, trt, ctrl_samples, trt_samples


def run_differential_expression(
    manifest: dict,
    matrix_path: str | Path,
    control_condition: str | None = None,
    treated_condition: str | None = None,
    *,
    pseudocount: float = 0.5,
    min_basemean: float = 5.0,
    prior_d0: float = 4.0,
    lfc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
) -> dict:
    """Run deterministic EB-moderated two-sample t-test DE analysis on a validated count matrix."""
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))
    for label, val, min_v, strict in (
        ("pseudocount", pseudocount, 0.0, True),
        ("min_basemean", min_basemean, 0.0, False),
        ("prior_d0", prior_d0, 0.0, True),
        ("lfc_threshold", lfc_threshold, 0.0, False),
    ):
        if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(float(val)):
            raise ValueError(f"{label} must be a finite number")
        if (strict and float(val) <= min_v) or (not strict and float(val) < min_v):
            op = ">" if strict else ">="
            raise ValueError(f"{label} must be {op} {min_v}")
    if (
        isinstance(padj_threshold, bool)
        or not isinstance(padj_threshold, (int, float))
        or not math.isfinite(float(padj_threshold))
        or not (0.0 < float(padj_threshold) <= 1.0)
    ):
        raise ValueError("padj_threshold must be a finite number in (0, 1]")

    ctrl, trt, ctrl_samples, trt_samples = _resolve_conditions(
        manifest, control_condition, treated_condition
    )
    expected_ids = {row["sample_id"] for row in manifest["samples"]}
    gene_ids, vectors = count_matrix._read_matrix(matrix_path, expected_ids, manifest=manifest)

    sample_ids = sorted(ctrl_samples + trt_samples)
    size_factors, pos_genes = compute_size_factors(sample_ids, vectors)
    n_c = len(ctrl_samples)
    n_t = len(trt_samples)
    df_pooled = float(n_c + n_t - 2)
    df_post = df_pooled + float(prior_d0)
    inv_term = math.sqrt(1.0 / n_c + 1.0 / n_t)

    per_gene: list[dict] = []
    pooled_vars: list[float] = []
    for g_idx, gid in enumerate(gene_ids):
        norm_c = [vectors[s][g_idx] / size_factors[s] for s in ctrl_samples]
        norm_t = [vectors[s][g_idx] / size_factors[s] for s in trt_samples]
        mean_c = sum(norm_c) / n_c
        mean_t = sum(norm_t) / n_t
        base_mean = (sum(norm_c) + sum(norm_t)) / (n_c + n_t)
        lfc = math.log2((mean_t + pseudocount) / (mean_c + pseudocount))

        yc = [math.log2(v + pseudocount) for v in norm_c]
        yt = [math.log2(v + pseudocount) for v in norm_t]
        mc = sum(yc) / n_c
        mt = sum(yt) / n_t
        sse = sum((v - mc) ** 2 for v in yc) + sum((v - mt) ** 2 for v in yt)
        s2 = sse / df_pooled
        pooled_vars.append(s2)
        per_gene.append({
            "gene_id": gid,
            "baseMean": base_mean,
            "mean_control": mean_c,
            "mean_treated": mean_t,
            "log2FoldChange": lfc,
            "diff_y": mt - mc,
            "s2": s2,
        })

    testable_vars = [r["s2"] for r in per_gene if r["baseMean"] >= float(min_basemean)]
    var_pool = testable_vars if testable_vars else pooled_vars
    v0 = float(statistics.median(var_pool)) if var_pool else 1e-6
    if not math.isfinite(v0) or v0 <= 0.0:
        pos_vars = [v for v in var_pool if v > 0.0]
        v0 = float(statistics.median(pos_vars)) if pos_vars else 1e-6

    tested_indices: list[int] = []
    tested_pvals: list[float] = []
    for idx, row in enumerate(per_gene):
        s2_post = (df_pooled * row["s2"] + float(prior_d0) * v0) / df_post
        se = math.sqrt(max(s2_post, 1e-12)) * inv_term
        t_stat = row["diff_y"] / se if se > 0.0 else 0.0
        pv = student_t_two_sided_p(t_stat, df_post)
        row["pvalue"] = pv
        row["padj"] = None
        if row["baseMean"] >= float(min_basemean):
            tested_indices.append(idx)
            tested_pvals.append(pv)

    adj = benjamini_hochberg(tested_pvals)
    for idx, padj_val in zip(tested_indices, adj):
        per_gene[idx]["padj"] = padj_val

    rows_out: list[dict] = []
    sig_up = 0
    sig_down = 0
    for row in sorted(per_gene, key=lambda r: r["gene_id"]):
        pa = row["padj"]
        lfc = row["log2FoldChange"]
        if pa is not None and pa < float(padj_threshold):
            if lfc >= float(lfc_threshold):
                sig_up += 1
            elif lfc <= -float(lfc_threshold):
                sig_down += 1
        rows_out.append({
            "gene_id": row["gene_id"],
            "baseMean": round(row["baseMean"], 6),
            "mean_control": round(row["mean_control"], 6),
            "mean_treated": round(row["mean_treated"], 6),
            "log2FoldChange": round(lfc, 6),
            "pvalue": float(f"{row['pvalue']:.10g}"),
            "padj": None if pa is None else float(f"{pa:.10g}"),
        })

    return {
        "cohort_id": manifest["cohort_id"],
        "control_condition": ctrl,
        "treated_condition": trt,
        "control_samples": ctrl_samples,
        "treated_samples": trt_samples,
        "positive_genes_for_size_factors": pos_genes,
        "size_factors": {sid: round(size_factors[sid], 8) for sid in sorted(size_factors)},
        "parameters": {
            "pseudocount": float(pseudocount),
            "min_basemean": float(min_basemean),
            "prior_df": df_pooled,
            "prior_d0": float(prior_d0),
            "posterior_df": df_post,
            "lfc_threshold": float(lfc_threshold),
            "padj_threshold": float(padj_threshold),
        },
        "v0_median_variance": round(v0, 10),
        "df_posterior": df_post,
        "total_genes": len(rows_out),
        "tested_genes": len(tested_indices),
        "independent_filtered_count": len(rows_out) - len(tested_indices),
        "sig_up": sig_up,
        "sig_down": sig_down,
        "rows": rows_out,
    }


def write_de_tsv(result: dict, out_path: str | Path) -> Path:
    """Write deterministic differential-expression TSV compatible with audit-de."""
    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "gene_id",
        "baseMean",
        "mean_control",
        "mean_treated",
        "log2FoldChange",
        "pvalue",
        "padj",
    ]
    with dest.open("w", encoding="utf-8", newline="\n") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        for row in result["rows"]:
            writer.writerow([
                row["gene_id"],
                f"{row['baseMean']:.6f}",
                f"{row['mean_control']:.6f}",
                f"{row['mean_treated']:.6f}",
                f"{row['log2FoldChange']:.6f}",
                f"{row['pvalue']:.10g}",
                "NA" if row["padj"] is None else f"{row['padj']:.10g}",
            ])
    return dest
