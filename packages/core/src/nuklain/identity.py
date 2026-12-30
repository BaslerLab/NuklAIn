"""Single-source identity constants and loader for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import tomllib
from pathlib import Path
from typing import Final

from pydantic import BaseModel, ConfigDict

ATTRIBUTION: Final[str] = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)


class IdentityTokens(BaseModel):
    """Locked canonical identifiers loaded from `identity.toml`."""

    model_config = ConfigDict(frozen=True)

    PROJECT_NAME: str = "NuklAIn"
    AGENT_NAME: str = "Fred"
    PY_PACKAGE: str = "nuklain"
    CLI_BIN: str = "nkl"
    CLI_ALIAS: str = "nuklain"
    MCP_NAME: str = "nuklain"
    DAEMON_BIN: str = "nuklain-daemon"
    SEQ_EXT: str = ".nkl"
    PLAN_EXT: str = ".nklplan.toml"
    WORKSPACE_DIR: str = ".nuklain"
    LICENSE: str = "MIT"
    REPO_URL: str = "https://github.com/BaslerLab/NuklAIn"
    APP_ID: str = "ch.unibas.biozentrum.basler.nuklain"
    ATTRIBUTION: str = ATTRIBUTION


def find_repo_root(start: Path | None = None) -> Path | None:
    """Locate the repository root containing `identity.toml`, if present."""
    cursor = (start or Path(__file__).resolve()).resolve()
    if cursor.is_file():
        cursor = cursor.parent
    for candidate in (cursor, *cursor.parents):
        if (candidate / "identity.toml").is_file():
            return candidate
    return None


def load_identity(search_start: Path | None = None) -> IdentityTokens:
    """Load `IdentityTokens` from `identity.toml`, falling back to bundled `_data` or defaults."""
    root = find_repo_root(search_start)
    if root is not None:
        identity_path = root / "identity.toml"
        if identity_path.is_file():
            data = tomllib.loads(identity_path.read_text(encoding="utf-8"))
            return IdentityTokens.model_validate(data)
    from nuklain.resources import get_bundled_data_root

    bundled = get_bundled_data_root()
    if bundled is not None:
        bundled_identity = bundled / "identity.toml"
        if bundled_identity.is_file():
            data = tomllib.loads(bundled_identity.read_text(encoding="utf-8"))
            return IdentityTokens.model_validate(data)
    return IdentityTokens()
