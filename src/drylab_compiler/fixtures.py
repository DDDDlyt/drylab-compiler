"""Deterministic synthetic cohort and count-matrix fixture generator."""

import json
from pathlib import Path
import random

from . import precheck, privacy_lint, schema
from .count_matrix import audit_count_matrix
from .de_audit import audit_de_table


PRESETS = ("clean", "degraded", "confounded", "outlier")


def generate_synthetic_fixture(
    preset: str,
    seed: int,
    out_dir: str | Path,
    num_genes: int = 120,
) -> dict:
    """Generate deterministic synthetic manifest.json and counts.tsv."""
    if preset not in PRESETS:
        raise ValueError(f"unsupported preset '{preset}'; expected one of {', '.join(PRESETS)}")
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise ValueError("seed must be an integer")
    if isinstance(num_genes, bool) or not isinstance(num_genes, int) or num_genes < 20:
        raise ValueError("num_genes must be an integer >= 20")

    rng = random.Random(seed)
    destination = Path(out_dir)
    destination.mkdir(parents=True, exist_ok=True)

    cohort_id = f"synthetic_{preset}_s{seed}"
    sample_specs = [
        ("control_1", "control", 1),
        ("control_2", "control", 2),
        ("control_3", "control", 3),
        ("treated_1", "treated", 1),
        ("treated_2", "treated", 2),
        ("treated_3", "treated", 3),
    ]

    design = []
    samples = []
    for idx, (sid, cond, rep) in enumerate(sample_specs):
        if preset == "confounded":
            batch = "batch_1" if cond == "control" else "batch_2"
        else:
            batch = "batch_1" if idx % 2 == 0 else "batch_2"
        design.append({
            "sample_id": sid,
            "condition": cond,
            "batch": batch,
            "replicate": rep,
        })
        if preset == "degraded" and sid == "treated_1":
            samples.append({
                "sample_id": sid,
                "rin": 5.5,
                "total_reads": 15000000,
                "q30_pct": 78.0,
                "mapping_rate_pct": 68.0,
                "rrna_pct": 20.0,
                "duplication_pct": 62.0,
                "strandedness": "reverse",
            })
        else:
            samples.append({
                "sample_id": sid,
                "rin": round(8.2 + rng.uniform(-0.3, 0.4), 2),
                "total_reads": int(26000000 + rng.randint(-1500000, 1500000)),
                "q30_pct": round(92.0 + rng.uniform(-1.0, 1.5), 2),
                "mapping_rate_pct": round(89.5 + rng.uniform(-1.5, 2.0), 2),
                "rrna_pct": round(4.5 + rng.uniform(-0.8, 1.2), 2),
                "duplication_pct": round(18.0 + rng.uniform(-2.0, 3.0), 2),
                "strandedness": "reverse",
            })

    manifest = {
        "cohort_id": cohort_id,
        "synthetic": True,
        "organism": "Homo sapiens (synthetic)",
        "assay": "RNA-seq",
        "design": design,
        "samples": samples,
    }
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))

    base_profile = [rng.randint(80, 600) for _ in range(num_genes)]
    # Keep ~8% zero baseline genes so zero inflation stays realistic and low (< 20%)
    for g in range(0, num_genes, 12):
        base_profile[g] = 0

    treated_profile = list(base_profile)
    for g in range(num_genes):
        if g % 9 == 1 and treated_profile[g] > 0:
            treated_profile[g] = int(treated_profile[g] * 1.45)

    sample_ids = [sid for sid, _, _ in sample_specs]
    matrix_rows: list[list[str]] = []
    for g in range(num_genes):
        gene_id = f"SYN_GENE_{g + 1:04d}"
        row = [gene_id]
        for sid, cond, _ in sample_specs:
            base_val = base_profile[g] if cond == "control" else treated_profile[g]
            if preset == "outlier" and sid == "treated_3":
                # Inverted/shuffled signal creates sharp negative/low correlation vs treated_1/2
                inv_idx = (num_genes - 1 - g)
                raw_inv = treated_profile[inv_idx]
                count = max(1, 700 - raw_inv) if raw_inv > 0 else 650
            elif preset == "degraded" and sid == "treated_1":
                # Heavy dropout (> 70% zeros) and low library size (< 10000)
                count = 0 if (g % 10) < 7 else max(1, int(base_val * 0.12))
            else:
                if base_val == 0:
                    count = 0
                else:
                    jitter = rng.uniform(0.92, 1.08)
                    count = max(1, int(round(base_val * jitter)))
            row.append(str(count))
        matrix_rows.append(row)

    manifest_path = destination / "manifest.json"
    counts_path = destination / "counts.tsv"
    with manifest_path.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False) + "\n")
    with counts_path.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write("\t".join(["gene_id", *sample_ids]) + "\n")
        for row in matrix_rows:
            stream.write("\t".join(row) + "\n")

    precheck_report = precheck.run(manifest)
    count_report = audit_count_matrix(manifest, counts_path)

    de_rng = random.Random(seed + 100003)
    de_path = destination / "de_results.tsv"
    de_rows = ["gene_id\tbaseMean\tlog2FoldChange\tpvalue\tpadj"]
    for g in range(num_genes):
        gene_id = f"SYN_GENE_{g + 1:04d}"
        base_mean = round(de_rng.uniform(40.0, 900.0), 2)
        if preset == "degraded" and g % 2 == 0:
            lfc = round(de_rng.uniform(-0.8, 0.8), 4)
            pval = round(de_rng.uniform(0.1, 0.98), 6)
            padj_str = "NA"
        elif preset == "outlier" and g < 22:
            # Skewed UP + 2 extreme LFC outliers
            lfc = round(de_rng.uniform(16.0, 22.0), 4) if g < 2 else round(de_rng.uniform(1.4, 3.2), 4)
            pval = round(de_rng.uniform(1e-8, 0.002), 8)
            padj_str = f"{min(0.04, pval * 5.0):.8f}"
        elif preset == "clean" and g < max(4, num_genes // 12):
            sign = 1.0 if g % 2 == 0 else -1.0
            lfc = round(sign * de_rng.uniform(1.3, 3.4), 4)
            pval = round(de_rng.uniform(1e-7, 0.003), 8)
            padj_str = f"{min(0.045, pval * 6.0):.8f}"
        else:
            lfc = round(de_rng.uniform(-0.7, 0.7), 4)
            pval = round(de_rng.uniform(0.08, 0.99), 6)
            padj_str = f"{min(1.0, pval * 1.15):.6f}"
        de_rows.append(f"{gene_id}\t{base_mean}\t{lfc}\t{pval}\t{padj_str}")
    with de_path.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write("\n".join(de_rows) + "\n")
    de_report = audit_de_table(manifest, de_path)

    return {
        "preset": preset,
        "seed": seed,
        "cohort_id": cohort_id,
        "manifest_path": str(manifest_path),
        "counts_path": str(counts_path),
        "de_path": str(de_path),
        "precheck_status": precheck_report["status"],
        "count_audit_status": count_report["status"],
        "de_audit_status": de_report["status"],
    }
