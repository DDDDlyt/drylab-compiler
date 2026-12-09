"""Public entry points for synthetic drylab manifest compilation."""

from .compiler import compile_manifest
from .privacy_lint import lint
from .schema import validate
from .triage import KBClient

__version__ = "0.1.0"
__all__ = ["compile_manifest", "lint", "validate", "KBClient"]
