"""Deterministic replicate, confounding, and sample QC checks."""

import collections
import math


def _gammaincc(a, x):
    """Compute the regularized upper incomplete gamma for positive a."""
    if x <= 0:
        return 1.0
    if x < a + 1:
        total = term = 1 / a
        for n in range(1, 200):
            term *= x / (a + n)
            total += term
            if abs(term) < abs(total) * 3e-14:
                break
        return 1 - math.exp(-x + a * math.log(x) - math.lgamma(a)) * total
    b = x + 1 - a
    c = 1e300
    d = 1 / b
    result = d
    for i in range(1, 200):
        coefficient = -i * (i - a)
        b += 2
        d = coefficient * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + coefficient / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        result *= d * c
        if abs(d * c - 1) < 3e-14:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * result


def _chi(rows):
    """Return a Pearson chi-square check; degenerate tables pass."""
    # Zero marginal categories carry no observations or degrees of freedom.
    rows = [row for row in rows if sum(row)]
    if rows:
        active = [j for j in range(len(rows[0])) if any(row[j] for row in rows)]
        rows = [[row[j] for j in active] for row in rows]
    row_count = len(rows)
    column_count = len(rows[0]) if rows else 0
    total = sum(map(sum, rows))
    if row_count < 2 or column_count < 2 or not total:
        return {"status": "PASS", "chi2": 0.0, "dof": 0,
                "p_value": 1.0}
    columns = [sum(row[j] for row in rows) for j in range(column_count)]
    sums = [sum(row) for row in rows]
    chi = 0.0
    for i in range(row_count):
        for j in range(column_count):
            expected = sums[i] * columns[j] / total
            if expected:
                chi += (rows[i][j] - expected) ** 2 / expected
    dof = (row_count - 1) * (column_count - 1)
    probability = _gammaincc(dof / 2, chi / 2)
    return {"status": "FAIL" if probability < .05 else "PASS",
            "chi2": chi, "dof": dof, "p_value": probability}


def _status(statuses):
    """Reduce check severities to the most severe status."""
    return "FAIL" if "FAIL" in statuses else (
        "WARN" if "WARN" in statuses else "PASS")


def run(m):
    """Check a schema-validated manifest and retain sample-level reasons."""
    reasons, findings, statuses = [], [], []
    groups = collections.Counter(row["condition"] for row in m["design"])
    sizes = list(groups.values())
    balance = []
    if any(size < 2 for size in sizes):
        reasons.append("INSUFFICIENT_REPLICATES")
        balance.append("FAIL")
    elif any(size < 3 for size in sizes):
        reasons.append("LOW_REPLICATE_COUNT")
        balance.append("WARN")
    if len(set(sizes)) > 1:
        reasons.append("IMBALANCED_GROUPS")
        balance.append("WARN")
    statuses.extend(balance)
    batches = sorted({row["batch"] for row in m["design"]})
    table = [[sum(row["batch"] == batch and row["condition"] == condition
                  for row in m["design"])
              for condition in sorted(groups)] for batch in batches]
    confounding = _chi(table)
    if confounding["status"] == "FAIL":
        reasons.append("BATCH_CONFOUNDED")
        statuses.append("FAIL")
    thresholds = (
        ("rin", "RIN", 5, 7, "low"),
        ("total_reads", "READS", 1e7, 2e7, "low"),
        ("q30_pct", "Q30", 75, 85, "low"),
        ("mapping_rate_pct", "MAPPING", 50, 75, "low"),
        ("rrna_pct", "RRNA", 30, 15, "high"),
        ("duplication_pct", "DUPLICATION", 75, 55, "high"),
    )
    for sample in m["samples"]:
        issues, codes = [], []
        for key, code, fail, warn, direction in thresholds:
            value = sample[key]
            bad = value < fail if direction == "low" else value > fail
            mid = value < warn if direction == "low" else value > warn
            if bad or mid:
                severity = "FAIL" if bad else "WARN"
                issues.append(key + ":" + severity)
                codes.append("QC_" + code + "_" + severity)
                statuses.append(severity)
        if issues:
            reasons.extend(codes)
            findings.append({"sample_id": sample["sample_id"],
                             "findings": sorted(issues),
                             "reason_codes": sorted(codes)})
    if len({sample["strandedness"] for sample in m["samples"]}) > 1:
        reasons.append("MIXED_STRANDEDNESS")
        statuses.append("FAIL")
    return {
        "cohort_id": m["cohort_id"], "status": _status(statuses),
        "reason_codes": sorted(set(reasons)),
        "checks": {
            "schema": {"status": "PASS"},
            "integrity": {"status": "PASS"},
            "replicate_balance": {"status": _status(balance),
                                  "group_sizes": dict(sorted(groups.items()))},
            "batch_condition_confounding": confounding,
        },
        "per_sample_findings": sorted(findings, key=lambda x: x["sample_id"]),
    }
