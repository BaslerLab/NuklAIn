"""Pydantic input, settings, and output schemas for the `workspace_ops` built-in tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from nuklain.registry.spec import BaseToolSettings

WorkspaceAction = Literal[
    "list_files",
    "read_file",
    "write_file",
    "run_command",
    "journal_list",
    "journal_undo",
]


class WorkspaceOpsInput(BaseModel):
    """Validated command payload for sandboxed workspace and `ChangeJournal` operations."""

    model_config = ConfigDict(extra="forbid")

    action: WorkspaceAction = Field(
        description="Workspace or ChangeJournal action to execute."
    )
    path: str | None = Field(
        default=None,
        description="Workspace-relative file or directory path for file operations.",
    )
    content: str | None = Field(
        default=None,
        description="UTF-8 file content written when `action='write_file'`.",
    )
    argv: list[str] | None = Field(
        default=None,
        description="Non-shell command argv vector executed inside `WorkspaceSandbox`.",
    )
    tx_id: str | None = Field(
        default=None,
        description="Target `ChangeJournal` transaction ID for `journal_undo` (defaults to latest).",
    )
    limit: int = Field(
        default=20,
        ge=1,
        le=100000,
        description="Maximum number of files or journal transactions returned.",
    )
    summary: str | None = Field(
        default=None,
        description="Human-readable reason recorded on `ChangeJournal` transactions.",
    )


class WorkspaceOpsSettings(BaseToolSettings):
    """Sandbox and telemetry settings for `workspace_ops`."""

    model_config = ConfigDict(extra="forbid")

    timeout_sec: float = Field(
        default=30.0,
        gt=0.0,
        le=300.0,
        description="Timeout in seconds for confined subprocess execution.",
    )
    max_read_bytes: int = Field(
        default=512_000,
        ge=1024,
        le=10_000_000,
        description="Maximum UTF-8 byte length returned by `read_file`.",
    )


class WorkspaceOpsOutput(BaseModel):
    """Structured response returned by `workspace_ops`."""

    model_config = ConfigDict(extra="forbid")

    status: Literal["ok", "warning", "error"] = "ok"
    action: str
    path: str | None = None
    files: list[str] = Field(default_factory=list)
    content: str | None = None
    command_result: dict[str, Any] | None = None
    transactions: list[dict[str, Any]] = Field(default_factory=list)
    tx_id: str | None = None
    sandbox_backend: str | None = None
    summary: str
    warnings: list[str] = Field(default_factory=list)
