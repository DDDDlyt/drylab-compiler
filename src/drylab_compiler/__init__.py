"""Public entry points for synthetic and public non-human GEO manifest compilation."""

from .compiler import compile_manifest
from .geo_adapter import import_geo_cohort, parse_series_matrix
from .privacy_lint import lint
from .schema import ALLOWED_NON_HUMAN_ORGANISMS, validate
from .triage import KBClient

__version__ = "0.5.0"
__all__ = [
    "ALLOWED_NON_HUMAN_ORGANISMS",
    "KBClient",
    "compile_manifest",
    "import_geo_cohort",
    "lint",
    "parse_series_matrix",
    "validate",
]
