"""Deterministic 4-layer configuration resolver and canonical JSON serialization.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import json
import tomllib
from collections.abc import Mapping
from pathlib import Path
from typing import Any, TypeVar

from pydantic import BaseModel

SettingsT = TypeVar("SettingsT", bound=BaseModel)


def canonical_json_dumps(obj: Any) -> str:
    """Serialize data deterministically with sorted keys and compact separators."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, default=str)


def compute_settings_sha256(data: Mapping[str, Any]) -> str:
    """Compute canonical `sha256:<hex>` hash of resolved tool settings."""
    payload = canonical_json_dumps(dict(data)).encode("utf-8")
    return f"sha256:{hashlib.sha256(payload).hexdigest()}"


def load_settings_file(path: Path) -> dict[str, Any]:
    """Load a `.toml` or `.json` settings file into a plain dictionary."""
    text = path.read_text(encoding="utf-8")
    suffix = path.suffix.lower()
    if suffix == ".toml":
        data = tomllib.loads(text)
    elif suffix == ".json":
        parsed = json.loads(text)
        if not isinstance(parsed, dict):
            raise ValueError(f"Settings JSON in {path} must decode to an object.")
        data = parsed
    else:
        raise ValueError(f"Unsupported settings file extension: {path.suffix}")
    return dict(data)


def _deep_merge(base: dict[str, Any], updates: Mapping[str, Any]) -> dict[str, Any]:
    """Deep-merge dictionaries deterministically without mutating inputs."""
    merged = dict(base)
    for key, value in updates.items():
        if value is None:
            continue
        existing = merged.get(key)
        if isinstance(existing, dict) and isinstance(value, Mapping):
            merged[key] = _deep_merge(existing, value)
        else:
            merged[key] = value
    return merged


class ConfigResolver:
    """Resolves settings strictly as Defaults < Workspace < File < Direct Overrides."""

    @staticmethod
    def resolve(
        model_cls: type[SettingsT],
        *,
        workspace_config: Mapping[str, Any] | None = None,
        settings_file: Path | None = None,
        overrides: Mapping[str, Any] | None = None,
    ) -> tuple[SettingsT, dict[str, Any], str]:
        """Resolve and validate settings, returning `(model, effective_dict, settings_sha256)`."""
        defaults = model_cls().model_dump(mode="json")
        merged = dict(defaults)
        if workspace_config:
            merged = _deep_merge(merged, workspace_config)
        if settings_file is not None:
            file_data = load_settings_file(settings_file)
            merged = _deep_merge(merged, file_data)
        if overrides:
            filtered = {k: v for k, v in overrides.items() if v is not None}
            merged = _deep_merge(merged, filtered)

        validated = model_cls.model_validate(merged)
        effective = validated.model_dump(mode="json")
        return validated, effective, compute_settings_sha256(effective)
