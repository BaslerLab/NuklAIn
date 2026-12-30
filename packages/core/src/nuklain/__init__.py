"""NuklAIn core package — deterministic sequence manipulation, cloning, and analysis.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Final

from nuklain.identity import ATTRIBUTION, IdentityTokens, find_repo_root, load_identity

__version__: Final[str] = "0.2.0"

__all__ = [
    "ATTRIBUTION",
    "IdentityTokens",
    "__version__",
    "find_repo_root",
    "load_identity",
]
