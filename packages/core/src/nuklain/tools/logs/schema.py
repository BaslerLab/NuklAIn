"""Pydantic v2 input, settings, and output schemas for the `logs` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.registry.spec import BaseToolSettings
from nuklain.storage.protocols import RunStatus

LogsAction = Literal["tail", "stats", "show", "replay"]


class LogsInput(BaseModel):
    """Input parameters for querying, summarizing, or replaying execution logs."""

    action: LogsAction = Field(
        default="tail",
        description="Operation to perform: `tail`, `stats`, `show`, or `replay`.",
    )
    run_id: str | None = Field(
        default=None,
        description="Target `run_id` required for `show` and `replay` actions.",
    )
    tool_id: str | None = Field(
        default=None,
        description="Optional `tool_id` filter used by `tail`.",
    )
    status: RunStatus | None = Field(
        default=None,
        description="Optional run status filter (`ok`, `validation_error`, `biological_failure`, `runtime_exception`).",
    )
    errors_only: bool = Field(
        default=False,
        description="When true in `tail` mode, return only non-`ok` runs.",
    )
    limit: int = Field(
        default=25,
        ge=1,
        le=5000,
        description="Maximum number of records returned by `tail`.",
    )


class LogsSettings(BaseToolSettings):
    """Configuration settings for selecting and reading the NuklAIn log backend."""

    backend: Literal["auto", "jsonl", "sqlite"] = Field(
        default="auto",
        description="Log store backend (`auto` reads `configs/logging.toml`).",
    )
    log_path: str | None = Field(
        default=None,
        description="Optional explicit path to a `.jsonl` or `.sqlite` log file.",
    )


class LogsOutput(BaseModel):
    """Structured response returned by the `logs` tool."""

    action: LogsAction
    records: list[dict[str, Any]] = Field(default_factory=list)
    stats: dict[str, dict[str, Any]] = Field(default_factory=dict)
    replayed_result: dict[str, Any] | None = None
    total_count: int = 0
