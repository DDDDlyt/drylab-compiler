"""Detect identifying text without treating numeric QC metrics as text."""

import re
import unicodedata


PATTERNS = (
    (r"patient[_ -]?name|patient[_ -]?id|姓名|患者|病人", "PII patient label"),
    (r"[\w.+-]+@[\w.-]+\.[A-Za-z]{2,}", "PII email"),
    (r"(?<!\d)1[3-9]\d{9}(?!\d)|(?<!\d)\d{3,4}-\d{7,8}(?!\d)"
     r"|\+\d{1,3}[\s-]\d{6,}(?!\d)", "PII phone"),
    (r"\b\d{15,18}[0-9Xx]?\b", "PII ID number"),
    (r"医院|hospital|clinic|medical center", "PII hospital marker"),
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
    """Return deterministic privacy errors for a synthetic manifest."""
    if not isinstance(m, dict):
        return ["PRIVACY_INVALID_MANIFEST: manifest must be object"]
    errors = set()
    if m.get("synthetic") is not True:
        errors.add("PRIVACY_SYNTHETIC_REQUIRED: synthetic must be true")
    for value in _strings(m):
        value = unicodedata.normalize("NFKC", value)
        value = "".join(c for c in value if unicodedata.category(c) != "Cf")
        for pattern, message in PATTERNS:
            if re.search(pattern, value, re.I):
                errors.add("PRIVACY_BLOCKED: " + message)
    return sorted(errors)
