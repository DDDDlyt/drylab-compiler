"""Validate synthetic and public non-human GEO sequencing manifests."""

import math
import re


ALLOWED_NON_HUMAN_ORGANISMS = frozenset({
    "Bombyx mori",
    "Drosophila melanogaster",
    "Arabidopsis thaliana",
    "Mus musculus",
    "Rattus norvegicus",
    "Danio rerio",
    "Caenorhabditis elegans",
    "Saccharomyces cerevisiae",
    "Escherichia coli",
})

GEO_ACCESSION_RE = re.compile(r"^GSE[0-9]{3,10}$")


def validate(m):
    """Return sorted validation errors, or an empty list for valid input."""
    if not isinstance(m, dict):
        return ["manifest must be object"]
    errors = []

    def string(value, label):
        if not isinstance(value, str) or not value.strip():
            errors.append(f"{label} must be non-empty string")
            return False
        return True

    for key in ("cohort_id", "organism", "assay"):
        string(m.get(key), key)
    cohort = m.get("cohort_id")
    if isinstance(cohort, str) and (
            ".." in cohort or any(c in cohort for c in "/\\:\0")
            or cohort.startswith(".") or cohort.endswith(".")):
        errors.append("cohort_id must not contain path traversal or edge dots")
    synthetic = m.get("synthetic")
    if synthetic is not True:
        if synthetic is False and m.get("governance") == "public_non_human_geo":
            geo_accession = m.get("geo_accession")
            if not isinstance(geo_accession, str) or not GEO_ACCESSION_RE.fullmatch(geo_accession):
                errors.append("geo_accession must match ^GSE[0-9]{3,10}$")
            if m.get("organism") not in ALLOWED_NON_HUMAN_ORGANISMS:
                errors.append("organism must be an allowed non-human model organism")
        else:
            errors.append("synthetic must be true")
    identifiers = {}
    for section in ("design", "samples"):
        rows = m.get(section)
        if not isinstance(rows, list) or not rows:
            errors.append(f"{section} must be non-empty list")
            continue
        ids = []
        for index, row in enumerate(rows):
            label = f"{section}[{index}]"
            if not isinstance(row, dict):
                errors.append(f"{label} must be object")
                continue
            if string(row.get("sample_id"), f"{label}.sample_id"):
                ids.append(row["sample_id"])
            if section == "design":
                for key in ("condition", "batch"):
                    string(row.get(key), f"{label}.{key}")
                value = row.get("replicate")
                if (isinstance(value, bool) or not isinstance(value, int)
                        or value < 1):
                    errors.append(f"{label}.replicate must be int >=1")
                continue
            string(row.get("strandedness"), f"{label}.strandedness")
            for key in ("rin", "total_reads", "q30_pct", "mapping_rate_pct",
                        "rrna_pct", "duplication_pct"):
                value = row.get(key)
                if (isinstance(value, bool)
                        or not isinstance(value, (int, float))):
                    errors.append(f"{label}.{key} must be numeric, not bool")
                    continue
                if (isinstance(value, float) and not math.isfinite(value)
                        or value < 0):
                    errors.append(f"{label}.{key} must be finite non-negative")
                limit = 10 if key == "rin" else 100
                if key != "total_reads" and value > limit:
                    errors.append(f"{label}.{key} must be <={limit}")
        if len(ids) != len(set(ids)):
            errors.append(f"{section} sample_id values must be unique")
        identifiers[section] = set(ids)
    if identifiers.get("design") != identifiers.get("samples"):
        errors.append("design and samples sample_id mismatch")
    return sorted(set(errors))
