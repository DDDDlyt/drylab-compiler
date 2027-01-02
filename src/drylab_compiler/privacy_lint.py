"""Detect identifying text without treating numeric QC metrics as text."""

import re
import unicodedata

from .schema import ALLOWED_NON_HUMAN_ORGANISMS, GEO_ACCESSION_RE


PATTERNS = (
    (r"patient[_ -]?name|patient[_ -]?id|姓名|患者|病人", "PII patient label"),
    (r"[\w.+-]+@[\w.-]+\.[A-Za-z]{2,}", "PII email"),
    (r"(?<!\d)1[3-9]\d{9}(?!\d)|(?<!\d)\d{3,4}-\d{7,8}(?!\d)"
     r"|\+\d{1,3}[\s-]\d{6,}(?!\d)", "PII phone"),
    (r"\b\d{15,18}[0-9Xx]?\b", "PII ID number"),
    (r"医院|hospital|clinic|medical center", "PII hospital marker"),
)

HUMAN_PATTERNS = (
    (r"\b(?:homo\s+sapiens|human|patient|clinical|hospital|9606)\b|(?<![A-Za-z0-9])(?:hg19|hg38|grch37|grch38)(?![A-Za-z0-9])|人类",
     "human or clinical marker"),
)


def _strings(value):
    """Yield string keys and values recursively from JSON containers."""
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for key, child in value.items():
            if isinstance(key, str):
                yield key
            yield from _strings(child)
    elif isinstance(value, list):
        for child in value:
            yield from _strings(child)


def lint(m):
    """Return deterministic privacy errors for synthetic or public GEO manifests."""
    if not isinstance(m, dict):
        return ["PRIVACY_INVALID_MANIFEST: manifest must be object"]
    errors = set()
    synthetic = m.get("synthetic")
    public_geo = (
        synthetic is False
        and m.get("governance") == "public_non_human_geo"
    )
    if synthetic is not True:
        if public_geo:
            geo_accession = m.get("geo_accession")
            if not isinstance(geo_accession, str) or not GEO_ACCESSION_RE.fullmatch(geo_accession):
                errors.add("PRIVACY_GOVERNANCE_ERROR: geo_accession must match ^GSE[0-9]{3,10}$")
            if m.get("organism") not in ALLOWED_NON_HUMAN_ORGANISMS:
                errors.add("PRIVACY_GOVERNANCE_ERROR: organism must be an allowed non-human model organism")
        else:
            errors.add("PRIVACY_SYNTHETIC_REQUIRED: synthetic must be true")
    for value in _strings(m):
        value = unicodedata.normalize("NFKC", value)
        value = "".join(c for c in value if unicodedata.category(c) != "Cf")
        for pattern, message in PATTERNS:
            if re.search(pattern, value, re.I):
                errors.add("PRIVACY_BLOCKED: " + message)
        if public_geo:
            for pattern, message in HUMAN_PATTERNS:
                if re.search(pattern, value, re.I):
                    errors.add("PRIVACY_BLOCKED: " + message)
    return sorted(errors)
