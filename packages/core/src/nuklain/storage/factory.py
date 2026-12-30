"""TOML-driven factory constructors for NuklAIn `HistoryStore` and `LogStore`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import tomllib
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field

from nuklain.resources import resolve_config_file
from nuklain.storage.inline_store import InlineHistoryStore
from nuklain.storage.jsonl_logs import JsonlLogStore
from nuklain.storage.protocols import (
    DEFAULT_SENSITIVE_SUBSTRINGS,
    HistoryStore,
    LogStore,
)
from nuklain.storage.sqlite_history import HybridHistoryStore, SQLiteHistoryStore
from nuklain.storage.sqlite_logs import SQLiteLogStore

__all__ = [
    "LoggingConfig",
    "StorageConfig",
    "create_history_store",
    "create_log_store",
    "load_logging_config",
    "load_storage_config",
]


class StorageConfig(BaseModel):
    """Configuration schema matching `configs/storage.toml`."""

    backend: Literal["inline", "sqlite", "hybrid"] = "inline"
    workspace_dir: str = ".nuklain"
    inline_dirname: str = "records"
    sqlite_filename: str = "history.sqlite"
    hybrid_inline_ops: int = Field(default=10, ge=0)


class LoggingConfig(BaseModel):
    """Configuration schema matching `configs/logging.toml`."""

    backend: Literal["jsonl", "sqlite"] = "jsonl"
    workspace_dir: str = ".nuklain"
    jsonl_filename: str = "execution.jsonl"
    sqlite_filename: str = "logs.sqlite"
    max_mb: float = Field(default=10.0, gt=0.0)
    backup_count: int = Field(default=5, ge=0)
    max_rows: int | None = Field(default=50000, ge=0)
    max_age_days: int | None = Field(default=30, ge=0)
    vacuum_on_prune: bool = True
    redact_keys: list[str] = Field(default_factory=lambda: list(DEFAULT_SENSITIVE_SUBSTRINGS))


def _resolve_config_file(
    filename: str,
    config_path: Path | None,
    workspace_root: Path | None,
) -> Path | None:
    if config_path is not None:
        return config_path
    return resolve_config_file(f"configs/{filename}", workspace_root=workspace_root)


def _resolve_workspace_dir(workspace_dir: str, workspace_root: Path | None) -> Path:
    ws_path = Path(workspace_dir)
    if ws_path.is_absolute():
        return ws_path
    base = workspace_root if workspace_root is not None else Path.cwd()
    return base / ws_path


def load_storage_config(
    config_path: Path | None = None,
    *,
    workspace_root: Path | None = None,
) -> StorageConfig:
    """Load `StorageConfig` from `configs/storage.toml`, falling back to schema defaults."""
    resolved = _resolve_config_file("storage.toml", config_path, workspace_root)
    if resolved is None:
        return StorageConfig()
    data = tomllib.loads(resolved.read_text(encoding="utf-8"))
    return StorageConfig.model_validate(data)


def load_logging_config(
    config_path: Path | None = None,
    *,
    workspace_root: Path | None = None,
) -> LoggingConfig:
    """Load `LoggingConfig` from `configs/logging.toml`, falling back to schema defaults."""
    resolved = _resolve_config_file("logging.toml", config_path, workspace_root)
    if resolved is None:
        return LoggingConfig()
    data = tomllib.loads(resolved.read_text(encoding="utf-8"))
    return LoggingConfig.model_validate(data)


def create_history_store(
    config_path: Path | None = None,
    *,
    workspace_root: Path | None = None,
    backend: Literal["inline", "sqlite", "hybrid"] | None = None,
    config: StorageConfig | None = None,
) -> HistoryStore:
    """Instantiate the configured `HistoryStore` backend (`inline` | `sqlite` | `hybrid`)."""
    cfg = config if config is not None else load_storage_config(
        config_path, workspace_root=workspace_root
    )
    selected_backend = backend if backend is not None else cfg.backend
    ws_dir = _resolve_workspace_dir(cfg.workspace_dir, workspace_root)

    if selected_backend == "inline":
        return InlineHistoryStore(ws_dir / cfg.inline_dirname)
    if selected_backend == "sqlite":
        return SQLiteHistoryStore(ws_dir / cfg.sqlite_filename)
    if selected_backend == "hybrid":
        return HybridHistoryStore(
            inline_dir=ws_dir / cfg.inline_dirname,
            sqlite_path=ws_dir / cfg.sqlite_filename,
            inline_ops=cfg.hybrid_inline_ops,
        )
    raise ValueError(f"Unsupported history storage backend: {selected_backend!r}")


def create_log_store(
    config_path: Path | None = None,
    *,
    workspace_root: Path | None = None,
    backend: Literal["jsonl", "sqlite"] | None = None,
    config: LoggingConfig | None = None,
) -> LogStore:
    """Instantiate the configured `LogStore` backend (`jsonl` | `sqlite`)."""
    cfg = config if config is not None else load_logging_config(
        config_path, workspace_root=workspace_root
    )
    selected_backend = backend if backend is not None else cfg.backend
    ws_dir = _resolve_workspace_dir(cfg.workspace_dir, workspace_root)
    redact = tuple(cfg.redact_keys)

    if selected_backend == "jsonl":
        return JsonlLogStore(
            ws_dir / cfg.jsonl_filename,
            max_mb=cfg.max_mb,
            backup_count=cfg.backup_count,
            redact_keys=redact,
        )
    if selected_backend == "sqlite":
        return SQLiteLogStore(
            ws_dir / cfg.sqlite_filename,
            vacuum_on_prune=cfg.vacuum_on_prune,
            redact_keys=redact,
        )
    raise ValueError(f"Unsupported log storage backend: {selected_backend!r}")
