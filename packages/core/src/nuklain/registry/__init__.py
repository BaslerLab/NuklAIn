"""Tool and plugin registry contracts, auto-discovery, and execution recorder for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.registry.loader import (
    RegisteredTool,
    ToolContractError,
    ToolNotFoundError,
    ToolRegistry,
    ToolSourceKind,
    format_tool_docs,
    get_default_registry,
    load_manifest,
    load_spec_from_dir,
    validate_tool_dir,
)
from nuklain.registry.recorder import (
    BiologicalFailureError,
    ExecutionRecorder,
    InvalidToolArgumentError,
    load_workspace_tool_config,
    resolve_log_store,
    run_tool,
)
from nuklain.registry.spec import (
    ActionContext,
    ActionResult,
    ActionSpec,
    BaseToolSettings,
    ScientificSource,
    ToolManifest,
    UIViewKind,
)

__all__ = [
    "ActionContext",
    "ActionResult",
    "ActionSpec",
    "BaseToolSettings",
    "BiologicalFailureError",
    "ExecutionRecorder",
    "InvalidToolArgumentError",
    "RegisteredTool",
    "ScientificSource",
    "ToolContractError",
    "ToolManifest",
    "ToolNotFoundError",
    "ToolRegistry",
    "ToolSourceKind",
    "UIViewKind",
    "format_tool_docs",
    "get_default_registry",
    "load_manifest",
    "load_spec_from_dir",
    "load_workspace_tool_config",
    "resolve_log_store",
    "run_tool",
    "validate_tool_dir",
]
