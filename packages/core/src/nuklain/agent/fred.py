"""OpenAI-compatible Fred copilot host, live context hydration, and reversible undo.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import importlib
import inspect
import json
import os
import re
import time
import tomllib
import uuid
from collections import OrderedDict
from collections.abc import AsyncIterator, Mapping, Sequence
from contextlib import suppress
from datetime import UTC, datetime
from pathlib import Path
from typing import Annotated, Any, Literal, cast
from urllib.parse import urlparse

import keyring
from openai import AsyncOpenAI
from pydantic import BaseModel, ConfigDict, Field, field_validator

from nuklain import __version__
from nuklain.agent.guards import (
    ReasoningLoopGuard,
    RepeatErrorBreaker,
    ToolCycleGuard,
    build_compact_agent_tools,
    clamp_completion_max_tokens,
    compact_conversation_history,
    compact_tool_result_for_llm,
    parse_fenced_tool_arguments,
    validate_agent_tool_call_guards,
)
from nuklain.agent.skills import SkillRegistry
from nuklain.config import canonical_json_dumps
from nuklain.identity import ATTRIBUTION
from nuklain.io.nkl_json import load_nkl, save_nkl
from nuklain.model.intervals import MoleculeType, Strand, Topology
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry, get_default_registry
from nuklain.registry.recorder import ExecutionRecorder, resolve_log_store
from nuklain.registry.spec import ActionContext
from nuklain.resources import resolve_config_file
from nuklain.storage.protocols import ExecutionLogRecord, redact_secrets

_KEYRING_SERVICE = "nuklain"
ThinkingMode = Literal["off", "fast", "auto", "deep"]


class MissingAPIKeyError(RuntimeError):
    """Raised when a remote LLM profile has no API key in env or OS keyring."""


class LLMProfile(BaseModel):
    """OpenAI-compatible LLM endpoint configuration loaded from `configs/llm_profiles.toml`."""

    name: str = "local_openai_compat"
    base_url: str = "http://127.0.0.1:11434/v1"
    model: str = "llama3.1:8b"
    thinking_mode: ThinkingMode = "auto"
    thinking_token_budget: int | None = None
    reasoning_effort: Literal["low", "medium", "high"] | None = None
    temperature: float = 0.0
    top_p: float | None = None
    presence_penalty: float | None = None
    frequency_penalty: float | None = None
    seed: int | None = None
    synthesis_enable_thinking: bool | None = None
    max_tokens: int = 4096
    max_steps: int = 50
    timeout_s: float = 60.0
    api_key_env: str = "NUKLAIN_API_KEY"
    extra_headers: dict[str, str] = Field(default_factory=dict)
    extra_body: dict[str, Any] = Field(default_factory=dict)


class OpenedConstructSummary(BaseModel):
    """Compact summary of an active construct tab hydrated into Fred's system context."""

    id: str
    name: str | None = None
    molecule: MoleculeType = "DNA"
    topology: Topology = "circular"
    length: int
    head_op: str | None = None
    feature_count: int = 0


class WorkspaceContext(BaseModel):
    """Compact live workspace state injected into Fred's prompt before each turn."""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    workspace_root: str | Path | None = "."
    open_constructs: list[OpenedConstructSummary] = Field(default_factory=list)
    open_records: dict[str, dict[str, Any]] = Field(default_factory=dict, exclude=True)
    active_construct_id: str | None = None
    selection: tuple[int, int] | None = None
    selection_1based: str | None = None
    selection_strand: Strand | None = None
    selection_summary: dict[str, Any] | None = None
    selected_primer_details: list[dict[str, Any]] = Field(default_factory=list)
    selected_features: list[str] = Field(default_factory=list)
    highlighted_residues: list[str] = Field(default_factory=list)
    recent_errors: list[str] = Field(default_factory=list)
    ui_state: dict[str, Any] = Field(default_factory=dict)
    confirm_policy: str = "autonomous_tracked"
    journal: Any | None = Field(default=None, exclude=True)
    sandbox: Any | None = Field(default=None, exclude=True)

    @field_validator("open_records", mode="before")
    @classmethod
    def _normalize_open_records(cls, value: Any) -> dict[str, dict[str, Any]]:
        if not value:
            return {}
        if isinstance(value, Mapping):
            out: dict[str, dict[str, Any]] = {}
            for key, item in value.items():
                if isinstance(item, SequenceRecord):
                    out[str(key)] = item.model_dump(mode="json", by_alias=True)
                elif isinstance(item, Mapping):
                    out[str(key)] = dict(item)
            return out
        return {}


class ThinkingDeltaEvent(BaseModel):
    """Streamed visible assistant token chunk emitted during a Fred turn."""

    type: Literal["thinking_delta"] = "thinking_delta"
    delta: str
    step: int = 0


AssistantDeltaEvent = ThinkingDeltaEvent


class ReasoningDeltaEvent(ThinkingDeltaEvent):
    """Streamed private reasoning or `<think>` token chunk separated from assistant prose."""

    type: Literal["reasoning_delta"] = "reasoning_delta"  # type: ignore[assignment]
    text: str
    delta: str = ""
    step: int = 0


class ToolCallStartedEvent(BaseModel):
    """Event emitted immediately before Fred invokes a mounted tool."""

    type: Literal["tool_call_started"] = "tool_call_started"
    call_id: str
    tool_id: str
    arguments: dict[str, Any] = Field(default_factory=dict)
    step: int


class ToolCallFinishedEvent(BaseModel):
    """Event emitted after a mounted tool call finishes or errors."""

    type: Literal["tool_call_finished"] = "tool_call_finished"
    call_id: str
    tool_id: str
    status: Literal["ok", "warning", "error"]
    duration_ms: float
    result: dict[str, Any] | None = None
    error: str | None = None
    step: int


class UICommandEvent(BaseModel):
    """Event emitted when Fred dispatches a UI navigation, selection, or pane command."""

    type: Literal["ui_command"] = "ui_command"
    command: dict[str, Any]
    step: int = 0


class UISettingsUpdatedEvent(BaseModel):
    """Event emitted when Fred updates plain-text UI TOML settings."""

    type: Literal["ui_settings_updated"] = "ui_settings_updated"
    settings: dict[str, Any]
    step: int = 0


class JournalTxEvent(BaseModel):
    """Event emitted when a Fred turn commits reversible mutations to `ChangeJournal`."""

    type: Literal["journal_tx"] = "journal_tx"
    tx_id: str
    summary: str
    actor: str = "fred"


class AssistantDoneEvent(BaseModel):
    """Terminal event emitted when Fred completes a turn."""

    type: Literal["assistant_done"] = "assistant_done"
    content: str
    steps: int
    tool_calls_count: int
    checkpoint_id: str | None = None
    tx_id: str | None = None


TurnCompleteEvent = AssistantDoneEvent


FredEvent = Annotated[
    ThinkingDeltaEvent
    | ReasoningDeltaEvent
    | ToolCallStartedEvent
    | ToolCallFinishedEvent
    | UICommandEvent
    | UISettingsUpdatedEvent
    | JournalTxEvent
    | AssistantDoneEvent,
    Field(discriminator="type"),
]


class ConstructCheckpoint(BaseModel):
    """Pre-turn state pointer enabling reversible DAG checkout or snapshot restore."""

    record_id: str
    target_op_id: str | None = None
    record_path: str | None = None
    snapshot: SequenceRecord | None = None


class FredCheckpoint(BaseModel):
    """Named undo checkpoint grouping one or more construct states before a Fred turn."""

    checkpoint_id: str
    label: str = ""
    constructs: list[ConstructCheckpoint] = Field(default_factory=list)


def load_llm_profile(
    profile_name: str | None = None,
    *,
    workspace_root: Path | None = None,
    thinking_mode: ThinkingMode | None = None,
) -> LLMProfile:
    """Load an `LLMProfile` from `configs/llm_profiles.toml` without storing any secrets."""
    path = resolve_config_file("configs/llm_profiles.toml", workspace_root=workspace_root)

    if path is not None and path.is_file():
        data = tomllib.loads(path.read_text(encoding="utf-8"))
        chosen = profile_name or str(data.get("default_profile") or "local_openai_compat")
        profiles = data.get("profiles", {})
        if not isinstance(profiles, Mapping) or chosen not in profiles:
            raise KeyError(f"LLM profile `{chosen}` not found in {path}")
        raw_profile = dict(profiles[chosen])
        raw_profile["name"] = chosen
        modes_tbl = data.get("thinking_modes", {})
        eff_mode = thinking_mode or raw_profile.get("thinking_mode")
        if (
            thinking_mode is not None
            and isinstance(modes_tbl, Mapping)
            and thinking_mode in modes_tbl
            and isinstance(modes_tbl[thinking_mode], Mapping)
        ):
            mode_cfg = dict(modes_tbl[thinking_mode])
            raw_profile["thinking_mode"] = thinking_mode
            for mfield in ("thinking_token_budget", "reasoning_effort", "temperature", "top_p", "synthesis_enable_thinking"):
                if mfield in mode_cfg:
                    raw_profile[mfield] = mode_cfg[mfield]
            if "enable_thinking" in mode_cfg and isinstance(raw_profile.get("extra_body"), Mapping):
                eb = dict(raw_profile["extra_body"])
                ctk = dict(eb.get("chat_template_kwargs") or {}) if isinstance(eb.get("chat_template_kwargs"), Mapping) else {}
                ctk["enable_thinking"] = bool(mode_cfg["enable_thinking"])
                eb["chat_template_kwargs"] = ctk
                raw_profile["extra_body"] = eb
        elif eff_mode is not None:
            raw_profile["thinking_mode"] = eff_mode
        return LLMProfile.model_validate(raw_profile)

    return LLMProfile(
        name=profile_name or "local_openai_compat",
        thinking_mode=thinking_mode or "auto",
    )


def _supports_vllm_extra_body(profile: LLMProfile) -> bool:
    host = (urlparse(profile.base_url).hostname or "").lower()
    hosted_non_vllm = {
        "api.openai.com",
        "generativelanguage.googleapis.com",
        "openrouter.ai",
        "api.anthropic.com",
    }
    return host not in hosted_non_vllm


_COMPLEX_DESIGN_TERMS: tuple[str, ...] = (
    "plan",
    "variant",
    "clon",
    "design",
    "primer",
    "gibson",
    "golden",
    "soe",
    "mutagen",
    "sdm",
    "fusion",
    "linker",
    "strategy",
    "compatible",
    "domesticate",
    "diagnostic",
    "protocol",
    "verify",
    "troubleshoot",
    "frame",
    "methylat",
    "bcli",
    "sanger",
)


def _is_complex_design_prompt(prompt: str) -> bool:
    low = (prompt or "").strip().lower()
    if not low:
        return False
    if len(low) > 200:
        return True
    return any(term in low for term in _COMPLEX_DESIGN_TERMS)


def _build_completion_kwargs(
    profile: LLMProfile,
    *,
    messages: list[dict[str, Any]],
    max_tokens: int,
    tools: list[dict[str, Any]] | None = None,
    is_synthesis: bool = False,
    step: int = 1,
    user_prompt: str = "",
    thinking_mode: ThinkingMode | None = None,
    force_disable_thinking: bool = False,
    strip_thinking_budget: bool = False,
) -> dict[str, Any]:
    """Build selective OpenAI-compatible `chat.completions.create` kwargs with thinking-mode routing."""
    temp = profile.temperature
    top_p = profile.top_p
    kwargs: dict[str, Any] = {
        "model": profile.model,
        "messages": cast(Any, messages),
        "temperature": temp,
        "max_tokens": max_tokens,
        "stream": True,
    }
    if tools is not None:
        kwargs["tools"] = cast(Any, tools)
    if top_p is not None:
        kwargs["top_p"] = top_p
    if profile.presence_penalty is not None:
        kwargs["presence_penalty"] = profile.presence_penalty
    if profile.frequency_penalty is not None:
        kwargs["frequency_penalty"] = profile.frequency_penalty
    if profile.seed is not None:
        kwargs["seed"] = profile.seed

    if _supports_vllm_extra_body(profile):
        extra = dict(profile.extra_body) if profile.extra_body else {}
        raw_ctk = extra.get("chat_template_kwargs")
        explicit_profile_disable = (
            isinstance(raw_ctk, Mapping)
            and raw_ctk.get("enable_thinking") is False
            and thinking_mode is None
        )
        mode_eff: ThinkingMode = thinking_mode or profile.thinking_mode
        if explicit_profile_disable:
            mode_eff = "off"

        merged_ctk = dict(raw_ctk) if isinstance(raw_ctk, Mapping) else {}
        budget: int | None = None
        if is_synthesis:
            enable_thinking = (
                profile.synthesis_enable_thinking
                if profile.synthesis_enable_thinking is not None
                else False
            )
            merged_ctk["enable_thinking"] = enable_thinking
            if not enable_thinking:
                extra.pop("thinking_token_budget", None)
        elif force_disable_thinking or mode_eff in {"off", "fast"}:
            enable_thinking = False
            merged_ctk["enable_thinking"] = False
            kwargs["temperature"] = 0.2
            if top_p is not None or mode_eff in {"off", "fast"}:
                kwargs["top_p"] = 0.85
            extra.pop("thinking_token_budget", None)
        elif mode_eff == "deep":
            enable_thinking = True
            merged_ctk["enable_thinking"] = True
            budget = profile.thinking_token_budget or 8192
            kwargs["temperature"] = max(profile.temperature, 0.6) if profile.temperature == 0.2 else profile.temperature
            if profile.top_p is None:
                kwargs["top_p"] = 0.95
        else:
            # "auto": deliberate cleanly on Step 1 of complex cloning/design tasks; fast on Steps 2..N & simple lookups.
            complex_first_step = step == 1 and _is_complex_design_prompt(user_prompt)
            if complex_first_step:
                enable_thinking = True
                merged_ctk["enable_thinking"] = True
                budget = profile.thinking_token_budget or 2048
            elif user_prompt.strip():
                enable_thinking = False
                merged_ctk["enable_thinking"] = False
                kwargs["temperature"] = 0.2
                if top_p is not None:
                    kwargs["top_p"] = 0.85
                extra.pop("thinking_token_budget", None)

        if merged_ctk:
            extra["chat_template_kwargs"] = merged_ctk
        if budget is not None and not strip_thinking_budget and "chat_template_kwargs" in extra and extra["chat_template_kwargs"].get("enable_thinking") is True:
            extra["thinking_token_budget"] = budget
        if extra:
            kwargs["extra_body"] = extra
    return kwargs


def _is_localhost_url(base_url: str) -> bool:
    host = (urlparse(base_url).hostname or "").lower()
    return host in {"127.0.0.1", "localhost", "::1"}


def _read_secret_from_user_files(var_name: str) -> str | None:
    """Fallback reader for ~/.opencode-secrets or ~/.bashrc if unset in os.environ."""
    if not var_name:
        return None
    try:
        home = Path.home()
        candidates = [home / ".opencode-secrets", home / ".bashrc"]
        pattern = re.compile(rf'^\s*(?:export\s+)?{re.escape(var_name)}\s*=\s*["\']?(.*?)["\']?\s*$')
        for fpath in candidates:
            if fpath.is_file():
                for line in fpath.read_text(encoding="utf-8", errors="ignore").splitlines():
                    match = pattern.match(line)
                    if match:
                        val = match.group(1).strip()
                        if val:
                            return val
    except Exception:
        pass
    return None


def resolve_api_key(
    profile: LLMProfile,
    *,
    allow_local_placeholder: bool = True,
) -> str | None:
    """Resolve API key strictly via environment variables, ~/.opencode-secrets fallback, or OS keyring."""
    env_val = os.environ.get(profile.api_key_env, "").strip()
    if env_val:
        return env_val

    file_val = _read_secret_from_user_files(profile.api_key_env)
    if file_val:
        return file_val

    for account in (profile.name, profile.api_key_env):
        try:
            kr_val = keyring.get_password(_KEYRING_SERVICE, account)
        except Exception:
            kr_val = None
        if kr_val and kr_val.strip():
            return kr_val.strip()

    if allow_local_placeholder and _is_localhost_url(profile.base_url):
        return "nuklain-local"
    return None


def store_api_key_in_keyring(profile_name: str, api_key: str) -> None:
    """Store an API key strictly inside the OS keyring (never written to disk)."""
    keyring.set_password(_KEYRING_SERVICE, profile_name, api_key)


def load_fred_system_prompt(workspace_root: Path | None = None) -> str:
    """Load `configs/prompts/fred_system.md` from workspace, repository root, or bundled `_data`."""
    path = resolve_config_file("configs/prompts/fred_system.md", workspace_root=workspace_root)
    if path is not None and path.is_file():
        return path.read_text(encoding="utf-8").strip()

    return (
        "# Fred System Prompt\n\n"
        f"{ATTRIBUTION}\n\n"
        "You are Fred, the interactive molecular biology copilot inside NuklAIn."
    )


def _summarize_record_dict(rec_id: str, rec: Mapping[str, Any]) -> OpenedConstructSummary:
    """Build an `OpenedConstructSummary` safely from a serialized `SequenceRecord` mapping."""
    raw_current = rec.get("current")
    current: Mapping[str, Any] = raw_current if isinstance(raw_current, Mapping) else {}
    seq_val = current.get("seq")
    raw_len = current.get("length")
    if isinstance(raw_len, int):
        length = int(raw_len)
    elif isinstance(seq_val, list):
        length = sum(len(str(chunk)) for chunk in seq_val)
    elif isinstance(seq_val, str):
        length = len(seq_val)
    else:
        length = 0
    raw_features = current.get("features")
    features: list[Any] = raw_features if isinstance(raw_features, list) else []
    molecule = str(rec.get("molecule") or "DNA")
    topology = str(rec.get("topology") or "circular")
    return OpenedConstructSummary(
        id=str(rec.get("id") or rec_id),
        name=str(rec["name"]) if rec.get("name") is not None else None,
        molecule=cast(MoleculeType, molecule if molecule in {"DNA", "RNA", "protein"} else "DNA"),
        topology=cast(Topology, topology if topology in {"circular", "linear"} else "circular"),
        length=length,
        head_op=str(rec["head_op"]) if rec.get("head_op") is not None else None,
        feature_count=len(features),
    )


def hydrate_workspace_context(
    *,
    workspace_root: Path | None = None,
    open_records: Sequence[SequenceRecord | Mapping[str, Any]]
    | Mapping[str, SequenceRecord | Mapping[str, Any]]
    | None = None,
    active_construct_id: str | None = None,
    selection: tuple[int, int] | None = None,
    selection_strand: Strand | None = None,
    selection_summary: Mapping[str, Any] | None = None,
    selected_primer_details: Sequence[Mapping[str, Any]] | None = None,
    selected_features: Sequence[str] | None = None,
    highlighted_residues: Sequence[str] | None = None,
    recent_errors: Sequence[str] | None = None,
    ui_state: Mapping[str, Any] | None = None,
    confirm_policy: str = "autonomous_tracked",
    journal: Any | None = None,
    sandbox: Any | None = None,
) -> WorkspaceContext:
    """Build compact live workspace context including active constructs and recent errors."""
    ws = (workspace_root or Path(".")).resolve()
    constructs: list[OpenedConstructSummary] = []
    record_map: dict[str, dict[str, Any]] = {}

    if isinstance(open_records, Mapping):
        for key, item in open_records.items():
            if isinstance(item, SequenceRecord):
                rec_dict = item.model_dump(mode="json", by_alias=True)
                record_map[item.id] = rec_dict
                constructs.append(_summarize_record_dict(item.id, rec_dict))
            elif isinstance(item, Mapping):
                rec_dict = dict(item)
                cid = str(rec_dict.get("id") or key)
                record_map[cid] = rec_dict
                constructs.append(_summarize_record_dict(cid, rec_dict))
    else:
        for idx, rec in enumerate(open_records or []):
            if isinstance(rec, SequenceRecord):
                rec_dict = rec.model_dump(mode="json", by_alias=True)
                record_map[rec.id] = rec_dict
                constructs.append(
                    OpenedConstructSummary(
                        id=rec.id,
                        name=rec.name,
                        molecule=rec.molecule,
                        topology=rec.topology,
                        length=rec.current.length,
                        head_op=rec.head_op,
                        feature_count=len(rec.current.features),
                    )
                )
            elif isinstance(rec, Mapping):
                rec_dict = dict(rec)
                cid = str(rec_dict.get("id") or f"construct_{idx + 1}")
                record_map[cid] = rec_dict
                constructs.append(_summarize_record_dict(cid, rec_dict))

    errors = list(recent_errors or [])
    if not errors:
        try:
            store = resolve_log_store(ws)
            rows = store.query(limit=20)
            for row in rows:
                if row.status != "ok":
                    errors.append(f"{row.run_id}:{row.tool_id}:{row.error_code or row.status}")
                if len(errors) >= 3:
                    break
        except Exception:
            pass

    resolved_active_id = active_construct_id or (constructs[0].id if constructs else None)
    resolved_sel_summary: dict[str, Any] | None = (
        dict(selection_summary) if isinstance(selection_summary, Mapping) else None
    )
    if (
        selection is not None
        and resolved_sel_summary is None
        and resolved_active_id
        and resolved_active_id in record_map
    ):
        try:
            from nuklain.tools.seq_inspect.tool import compute_selection_summary

            rec_obj = SequenceRecord.model_validate(record_map[resolved_active_id])
            resolved_sel_summary = compute_selection_summary(
                rec_obj,
                selection[0],
                selection[1],
                strand=selection_strand or 1,
                workspace_root=ws,
                include_cut_sites=False,
            )
        except Exception:
            resolved_sel_summary = None

    return WorkspaceContext(
        workspace_root=str(ws),
        open_constructs=constructs,
        open_records=record_map,
        active_construct_id=resolved_active_id,
        selection=selection,
        selection_1based=(f"{selection[0] + 1}..{selection[1]}" if selection is not None else None),
        selection_strand=selection_strand,
        selection_summary=resolved_sel_summary,
        selected_primer_details=[
            dict(item) for item in (selected_primer_details or []) if isinstance(item, Mapping)
        ][:20],
        selected_features=list(selected_features or []),
        highlighted_residues=list(highlighted_residues or []),
        recent_errors=errors,
        ui_state=dict(ui_state or {}),
        confirm_policy=confirm_policy,
        journal=journal,
        sandbox=sandbox,
    )


def build_system_message(
    base_prompt: str,
    context: WorkspaceContext,
    tool_ids: Sequence[str],
) -> str:
    """Hydrate Fred's system prompt with compact live workspace context, skills, and tool index."""
    ctx_payload = redact_secrets(context.model_dump(mode="json"))
    if not ctx_payload.get("open_constructs") and context.open_records:
        ctx_payload["open_constructs"] = [
            _summarize_record_dict(cid, rec).model_dump(mode="json")
            for cid, rec in context.open_records.items()
        ]
    ws_path = Path(context.workspace_root).resolve() if context.workspace_root else None
    skills_block = ""
    try:
        skills_index = SkillRegistry.discover(workspace_root=ws_path).render_compact_index()
        if skills_index:
            skills_block = f"\n\n## Curated Playbooks (`load_skill`)\n{skills_index}"
    except Exception:
        skills_block = ""
    tools_line = ", ".join(sorted(tool_ids))
    workspace_first_line = (
        ""
        if ("workspace_ops.list_files" in base_prompt and "vector_library" in base_prompt)
        else (
            "Search Strategy: Always check local workspace files (`workspace_ops.list_files`) "
            "and `vector_library` before querying external databases (`ncbi`/`ensembl`).\n"
        )
    )
    return (
        f"{base_prompt.rstrip()}\n\n"
        "## Live Workspace Context\n"
        f"```json\n{canonical_json_dumps(ctx_payload)}\n```"
        f"{skills_block}\n\n"
        f"{workspace_first_line}"
        f"Mounted Tools: {tools_line}\n"
        "Documentation Resources: `nuklain://docs/<tool_id>` (callable via `read_tool_docs`).\n"
    )


def build_openai_tools(
    registry: ToolRegistry,
    *,
    compact: bool = True,
) -> list[dict[str, Any]]:
    """Convert registered `ActionSpec`s plus `read_tool_docs` into OpenAI function tools."""
    if compact:
        return build_compact_agent_tools(registry)

    tools: list[dict[str, Any]] = [
        {
            "type": "function",
            "function": {
                "name": "read_tool_docs",
                "description": (
                    "Read a NuklAIn tool or plugin README.md and manifest.toml scientific "
                    "citations (`nuklain://docs/<tool_id>`)."
                ),
                "parameters": {
                    "type": "object",
                    "properties": {
                        "tool_id": {
                            "type": "string",
                            "description": "Registered tool or plugin ID.",
                        }
                    },
                    "required": ["tool_id"],
                },
            },
        },
        {
            "type": "function",
            "function": {
                "name": "load_skill",
                "description": (
                    "Load full domain guidance and playbook instructions for a NuklAIn skill ID."
                ),
                "parameters": {
                    "type": "object",
                    "properties": {
                        "skill_id": {
                            "type": "string",
                            "description": "Curated skill ID listed in the system prompt Skills index.",
                        }
                    },
                    "required": ["skill_id"],
                },
            },
        },
    ]

    for spec in registry.list_tools():
        in_schema = spec.input_model.model_json_schema()
        set_schema = spec.settings_model.model_json_schema()
        tools.append(
            {
                "type": "function",
                "function": {
                    "name": spec.manifest.id,
                    "description": (
                        f"{spec.manifest.summary} "
                        f"[category={spec.manifest.category}, docs=nuklain://docs/{spec.manifest.id}]"
                    ),
                    "parameters": {
                        "type": "object",
                        "properties": {
                            "input": in_schema,
                            "settings": {
                                "type": "object",
                                "description": "Optional partial overrides matching Settings schema.",
                                "properties": set_schema.get("properties", {}),
                                "additionalProperties": True,
                            },
                        },
                        "required": ["input"],
                    },
                },
            }
        )
    return tools


def revert_record(
    current: SequenceRecord,
    target_op_id: str | None,
    *,
    fallback_snapshot: SequenceRecord | None = None,
) -> SequenceRecord:
    """Restore `current` to `target_op_id` via `history.dag.checkout_state` or snapshot fallback."""
    if current.head_op == target_op_id and fallback_snapshot is not None:
        return fallback_snapshot.model_copy(deep=True)
    try:
        dag_mod = importlib.import_module("nuklain.history.dag")
        checkout_fn = getattr(dag_mod, "checkout_state", None)
        if callable(checkout_fn):
            restored = checkout_fn(current, target_op_id)
            if isinstance(restored, SequenceRecord):
                return restored
    except Exception:
        pass
    if fallback_snapshot is not None:
        return fallback_snapshot.model_copy(deep=True)
    raise RuntimeError(
        f"Unable to revert `{current.id}` to `{target_op_id}` without DAG history or snapshot."
    )


class _ThinkStreamSplitter:
    """Incremental chunk parser separating `<think>...</think>` reasoning from assistant text."""

    _OPEN_TAG = "<think>"
    _CLOSE_TAG = "</think>"

    def __init__(self) -> None:
        self._buf = ""
        self._in_think = False
        self._skip_post_think_newlines = False

    @staticmethod
    def _trailing_prefix_len(buf: str, tag: str) -> int:
        low = buf.lower()
        max_k = min(len(low), len(tag) - 1)
        for k in range(max_k, 0, -1):
            if low.endswith(tag[:k]):
                return k
        return 0

    def feed(self, chunk: str) -> tuple[list[str], list[str]]:
        if not chunk:
            return [], []
        self._buf += chunk
        return self._drain(final=False)

    def flush(self) -> tuple[list[str], list[str]]:
        return self._drain(final=True)

    def _drain(self, *, final: bool) -> tuple[list[str], list[str]]:
        reasoning_out: list[str] = []
        visible_out: list[str] = []

        while self._buf:
            if self._in_think:
                close_idx = self._buf.lower().find(self._CLOSE_TAG)
                if close_idx != -1:
                    if close_idx > 0:
                        reasoning_out.append(self._buf[:close_idx])
                    self._buf = self._buf[close_idx + len(self._CLOSE_TAG) :]
                    self._in_think = False
                    self._skip_post_think_newlines = True
                    continue
                if final:
                    reasoning_out.append(self._buf)
                    self._buf = ""
                    break
                hold = self._trailing_prefix_len(self._buf, self._CLOSE_TAG)
                emit_end = len(self._buf) - hold
                if emit_end > 0:
                    reasoning_out.append(self._buf[:emit_end])
                    self._buf = self._buf[emit_end:]
                break

            if self._skip_post_think_newlines:
                stripped = self._buf.lstrip("\r\n")
                if not stripped:
                    self._buf = ""
                    break
                self._buf = stripped
                self._skip_post_think_newlines = False

            open_idx = self._buf.lower().find(self._OPEN_TAG)
            if open_idx != -1:
                if open_idx > 0:
                    visible_out.append(self._buf[:open_idx])
                self._buf = self._buf[open_idx + len(self._OPEN_TAG) :]
                self._in_think = True
                continue

            if final:
                visible_out.append(self._buf)
                self._buf = ""
                break
            hold = self._trailing_prefix_len(self._buf, self._OPEN_TAG)
            emit_end = len(self._buf) - hold
            if emit_end > 0:
                visible_out.append(self._buf[:emit_end])
                self._buf = self._buf[emit_end:]
            break

        return reasoning_out, visible_out


def _extract_chunk_parts(
    chunk: Any,
) -> tuple[str | None, str | None, list[Any] | None]:
    """Extract `(reasoning_delta, content_delta, tool_call_deltas)` from a streamed chunk."""
    choices = getattr(chunk, "choices", None)
    if not choices:
        return None, None, None
    choice = choices[0]
    delta = getattr(choice, "delta", None)
    if delta is not None:
        reasoning = getattr(delta, "reasoning_content", None) or getattr(delta, "reasoning", None)
        reasoning_str = reasoning if isinstance(reasoning, str) and reasoning else None
        content = getattr(delta, "content", None)
        content_str = content if isinstance(content, str) and content else None
        tool_calls = getattr(delta, "tool_calls", None)
        return reasoning_str, content_str, tool_calls

    message = getattr(choice, "message", None)
    if message is not None:
        msg_reasoning = getattr(message, "reasoning_content", None) or getattr(
            message, "reasoning", None
        )
        reasoning_str = (
            msg_reasoning if isinstance(msg_reasoning, str) and msg_reasoning else None
        )
        msg_content = getattr(message, "content", None)
        content_str = msg_content if isinstance(msg_content, str) and msg_content else None
        msg_tools = getattr(message, "tool_calls", None)
        return reasoning_str, content_str, msg_tools
    return None, None, None


def _extract_chunk_fields(
    chunk: Any,
) -> tuple[str | None, list[Any] | None]:
    """Extract text delta and tool_call deltas from a streamed OpenAI chunk or response."""
    reasoning_str, content_str, tool_calls = _extract_chunk_parts(chunk)
    parts = [p for p in (reasoning_str, content_str) if p]
    return ("".join(parts) if parts else None), tool_calls


_MUTATING_BIO_TOOLS: frozenset[str] = frozenset(
    {
        "annotate",
        "convert",
        "crispr_design",
        "digest",
        "gibson",
        "golden_gate",
        "ligation",
        "pcr",
        "render_figure",
        "seq_edit",
        "soe_pcr",
        "translate",
    }
)


def _extract_tx_id(obj: Any) -> str | None:
    if isinstance(obj, str) and obj:
        return obj
    if isinstance(obj, Mapping):
        val = obj.get("tx_id") or obj.get("id")
        return str(val) if val else None
    val = getattr(obj, "tx_id", None) or getattr(obj, "id", None)
    return str(val) if val else None


def _call_adaptive_sync(fn: Any, *args: Any, **candidates: Any) -> Any:
    sig = inspect.signature(fn)
    params = sig.parameters
    accepts_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    kwargs = (
        {k: v for k, v in candidates.items() if v is not None}
        if accepts_kw
        else {k: v for k, v in candidates.items() if k in params and v is not None}
    )
    return fn(*args, **kwargs)


def _is_mutating_tool_call(tool_name: str, args_dict: Mapping[str, Any]) -> bool:
    inner = args_dict.get("input") if isinstance(args_dict.get("input"), Mapping) else args_dict
    action = str(inner.get("action") or "") if isinstance(inner, Mapping) else ""
    if tool_name == "workspace_ops":
        return action in {"write_file", "run_command"}
    if tool_name == "ui_control":
        return action == "update_settings"
    if tool_name == "wizard_run":
        return action in {"run", "update_settings"}
    return tool_name in _MUTATING_BIO_TOOLS


def _record_turn_in_journal(
    context: WorkspaceContext,
    *,
    workspace_root: Path,
    mutations: list[dict[str, Any]],
    checkpoint_id: str | None,
    summary: str,
) -> str | None:
    """Commit a turn-level ChangeJournal transaction when mutations occurred."""
    if not mutations:
        return None

    journal = context.journal
    if journal is None:
        ws_candidate = context.workspace_root or workspace_root
        ws_path = Path(ws_candidate) if ws_candidate else workspace_root
        try:
            journal_mod = importlib.import_module("nuklain.journal")
            cls = getattr(journal_mod, "ChangeJournal", None)
            if cls is not None:
                journal = _call_adaptive_sync(cls, workspace_root=ws_path, root=ws_path)
        except Exception:
            journal = None

    child_tx_id = next(
        (str(m["tx_id"]) for m in reversed(mutations) if m.get("tx_id")),
        None,
    )
    if journal is None:
        return child_tx_id

    for method_name in ("record_turn", "record_fred_turn", "append"):
        fn = getattr(journal, method_name, None)
        if callable(fn):
            try:
                res = _call_adaptive_sync(
                    fn,
                    actor="fred",
                    summary=summary,
                    mutations=mutations,
                    checkpoint_id=checkpoint_id,
                )
                tx_id = _extract_tx_id(res)
                if tx_id:
                    return tx_id
            except Exception:
                pass

    if child_tx_id:
        return child_tx_id

    if any(m.get("tool_id") == "ui_control" for m in mutations):
        list_fn = getattr(journal, "list_entries", None)
        if callable(list_fn):
            try:
                entries = list_fn(limit=10, include_reverted=False)
            except TypeError:
                try:
                    entries = list_fn()
                except Exception:
                    entries = []
            except Exception:
                entries = []
            unreverted = [
                e
                for e in (entries or [])
                if not (
                    (
                        getattr(e, "status", None) == "reverted"
                        or bool(getattr(e, "reverted", False))
                    )
                    if not isinstance(e, dict)
                    else (
                        e.get("status") == "reverted"
                        or bool(e.get("reverted", False))
                    )
                )
            ]
            if unreverted:
                first_ts = (
                    getattr(unreverted[0], "timestamp", None)
                    or getattr(unreverted[0], "created_at", None)
                    or (
                        (
                            unreverted[0].get("timestamp")
                            or unreverted[0].get("created_at")
                        )
                        if isinstance(unreverted[0], dict)
                        else ""
                    )
                )
                last_ts = (
                    getattr(unreverted[-1], "timestamp", None)
                    or getattr(unreverted[-1], "created_at", None)
                    or (
                        (
                            unreverted[-1].get("timestamp")
                            or unreverted[-1].get("created_at")
                        )
                        if isinstance(unreverted[-1], dict)
                        else ""
                    )
                )
                newest = (
                    unreverted[-1]
                    if str(last_ts or "") > str(first_ts or "")
                    else unreverted[0]
                )
                found_tx = _extract_tx_id(newest)
                if found_tx:
                    return found_tx

    begin_fn = getattr(journal, "begin_transaction", None) or getattr(journal, "begin", None)
    commit_fn = getattr(journal, "commit_transaction", None) or getattr(journal, "commit", None)
    if callable(begin_fn):
        try:
            tx_obj = _call_adaptive_sync(begin_fn, actor="fred", summary=summary)
            tx_id = _extract_tx_id(tx_obj)
            if callable(commit_fn):
                _call_adaptive_sync(commit_fn, tx_id=tx_id, summary=summary)
            return tx_id or child_tx_id
        except Exception:
            pass

    return child_tx_id


def _fallback_synthesis_text(
    tool_outcomes: Sequence[Mapping[str, Any]],
    *,
    extra_note: str | None = None,
) -> str:
    """Build a guaranteed non-empty textual summary from observed tool calls."""
    if not tool_outcomes:
        return extra_note or "Completed turn without tool calls."
    header = extra_note or "Reached step budget; summary of executed tool operations:"
    lines = [header]
    for entry in tool_outcomes:
        tid = entry.get("tool_id", "unknown")
        status = entry.get("status", "unknown")
        err = entry.get("error")
        if err:
            lines.append(f"- `{tid}` [{status}]: {err}")
        else:
            detail = entry.get("summary") or "completed"
            lines.append(f"- `{tid}` [{status}]: {detail}")
    return "\n".join(lines)


async def _close_stream_response(response: Any) -> None:
    """Close/abort an active LLM stream response cleanly on cancellation or loop guard."""
    for attr in ("aclose", "close"):
        fn = getattr(response, attr, None)
        if callable(fn):
            try:
                res = fn()
                if inspect.isawaitable(res):
                    await res
                return
            except Exception:
                pass


_CANCEL_SENTINEL = object()
_STALL_TIMEOUT_SENTINEL = object()


async def _await_with_cancel(
    awaitable: Any,
    cancel_event: asyncio.Event | None,
    *,
    timeout_s: float | None = None,
) -> Any:
    """Await `awaitable` while racing against `cancel_event.wait()` and optional `timeout_s`."""
    if cancel_event is None and timeout_s is None:
        return await awaitable
    if cancel_event is not None and cancel_event.is_set():
        if inspect.iscoroutine(awaitable):
            awaitable.close()
        return _CANCEL_SENTINEL

    op_task: asyncio.Future[Any] = asyncio.ensure_future(awaitable)
    cancel_task: asyncio.Task[bool] | None = (
        asyncio.create_task(cancel_event.wait()) if cancel_event is not None else None
    )
    wait_tasks: set[asyncio.Future[Any]] = {op_task}
    if cancel_task is not None:
        wait_tasks.add(cancel_task)
    try:
        done, _ = await asyncio.wait(
            wait_tasks,
            timeout=timeout_s if (timeout_s is not None and timeout_s > 0) else None,
            return_when=asyncio.FIRST_COMPLETED,
        )
        if not done:
            if not op_task.done():
                op_task.cancel()
                with suppress(BaseException):
                    await op_task
            return _STALL_TIMEOUT_SENTINEL
        if cancel_task is not None and cancel_task in done and cancel_event is not None and cancel_event.is_set():
            if not op_task.done():
                op_task.cancel()
                with suppress(BaseException):
                    await op_task
            return _CANCEL_SENTINEL
        return await op_task
    finally:
        if cancel_task is not None and not cancel_task.done():
            cancel_task.cancel()
            with suppress(BaseException):
                await cancel_task


def _list_workspace_sequence_files(workspace_root: Path, limit: int = 25) -> list[str]:
    """Return workspace-relative sequence files (reusing `ui_control.tool` discovery)."""
    try:
        from nuklain.tools.ui_control.tool import list_workspace_sequence_files

        return list_workspace_sequence_files(workspace_root, limit=limit)
    except Exception:
        return []


def _format_cli_workspace_context(
    context: WorkspaceContext,
    workspace_root: Path,
    user_prompt: str,
) -> str:
    """Prepend compact workspace and construct summary for sandboxed CLI agents."""
    construct_lines: list[str] = []
    for rec in context.open_constructs[:12]:
        active_mark = " (active)" if rec.id == context.active_construct_id else ""
        label = rec.name or rec.id
        construct_lines.append(
            f"- {rec.id} [{label}]{active_mark}: {rec.molecule}, {rec.topology}, {rec.length} bp"
        )
    if not construct_lines and context.open_records:
        for cid, raw in list(context.open_records.items())[:12]:
            active_mark = " (active)" if cid == context.active_construct_id else ""
            topo = str(raw.get("topology") or "circular")
            mol = str(raw.get("molecule") or "DNA")
            raw_cur = raw.get("current")
            cur: Mapping[str, Any] = raw_cur if isinstance(raw_cur, Mapping) else {}
            length = cur.get("length", 0)
            name = raw.get("name") or cid
            construct_lines.append(f"- {cid} [{name}]{active_mark}: {mol}, {topo}, {length} bp")
    constructs_block = "\n".join(construct_lines) if construct_lines else "- (none currently open)"
    ws_files = _list_workspace_sequence_files(workspace_root, limit=25)
    ws_files_block = ", ".join(ws_files) if ws_files else "(none)"
    sel_line = ""
    if context.selection is not None:
        sel_line = f"active_selection_0based: {context.selection[0]}..{context.selection[1]}\n"
    return (
        "[NuklAIn Workspace Context]\n"
        f"workspace_root: {workspace_root}\n"
        f"workspace_sequence_files: {ws_files_block}\n"
        f"active_construct_id: {context.active_construct_id or 'none'}\n"
        f"{sel_line}"
        "open_constructs:\n"
        f"{constructs_block}\n"
        "To open a workspace sequence file or library vector in the UI, call "
        'nuklain_ui_control with {"action": "open_construct", "path": "<file_or_vector_id>"}.\n'
        "MCP tools attached (server 'nuklain'): nuklain_seq_inspect, nuklain_seq_edit, "
        "nuklain_convert, nuklain_pcr, nuklain_soe_pcr, nuklain_digest, nuklain_enzyme_info, "
        "nuklain_primer_design, nuklain_gibson, nuklain_golden_gate, nuklain_ligation, "
        "nuklain_cloning_strategy, nuklain_align, nuklain_connectors, nuklain_annotate, "
        "nuklain_render_figure, nuklain_ui_control, nuklain_workspace_ops.\n\n"
        f"{user_prompt}"
    )


def _record_fred_crash(
    exc: BaseException,
    *,
    component: str,
    workspace_root: Path,
    extra: Mapping[str, Any] | None = None,
) -> None:
    """Best-effort crash logging via `nuklain.diagnostics.record_crash` when present."""
    try:
        from nuklain.diagnostics import record_crash
    except Exception:
        return
    try:
        details_dict = dict(extra or {})
        sig = inspect.signature(record_crash)
        params = sig.parameters
        if {"workspace_root", "source", "error"} <= set(params):
            record_crash(
                workspace_root=workspace_root,
                source=component,
                error=exc,
                details=details_dict,
            )
            return
        try:
            _call_adaptive_sync(
                record_crash,
                exc,
                source=component,
                component=component,
                workspace_root=workspace_root,
                details=details_dict,
                context=details_dict,
            )
        except TypeError:
            _call_adaptive_sync(
                record_crash,
                exc=exc,
                error=exc,
                source=component,
                component=component,
                workspace_root=workspace_root,
                details=details_dict,
                context=details_dict,
            )
    except Exception:
        pass


def _record_fred_turn(workspace_root: Path | None, payload: Mapping[str, Any]) -> None:
    """Best-effort per-turn diagnostic log written to `.nuklain/fred_turns.jsonl`."""
    if workspace_root is None:
        return
    try:
        log_path = workspace_root / ".nuklain" / "fred_turns.jsonl"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        line = json.dumps(dict(payload), default=str, ensure_ascii=False)
        with log_path.open("a", encoding="utf-8") as fh:
            fh.write(line + "\n")
    except Exception:
        pass


class FredAgent:
    """Provider-agnostic OpenAI-compatible copilot mounting NuklAIn tools and DAG undo."""

    def __init__(
        self,
        *,
        registry: ToolRegistry | None = None,
        recorder: ExecutionRecorder | None = None,
        profile: LLMProfile | None = None,
        profile_name: str | None = None,
        workspace_root: Path | None = None,
        client: Any | None = None,
        http_client: Any | None = None,
        api_key: str | None = None,
        chunk_stall_timeout_s: float | None = None,
    ) -> None:
        self.workspace_root = (workspace_root or Path(".")).resolve()
        self.registry = registry or get_default_registry()
        self.recorder = recorder or ExecutionRecorder(
            workspace_root=self.workspace_root,
            registry=self.registry,
        )
        self.profile = profile or load_llm_profile(profile_name, workspace_root=self.workspace_root)
        self._explicit_client = client
        self._http_client = http_client
        self._explicit_api_key = api_key
        self.chunk_stall_timeout_s = chunk_stall_timeout_s
        self._checkpoints: list[FredCheckpoint] = []
        self._messages: list[dict[str, Any]] = []
        self._ephemeral_records: OrderedDict[str, dict[str, Any]] = OrderedDict()
        self._strip_thinking_budget: bool = False

    def _cache_ephemeral_record(self, rec_dict: Mapping[str, Any]) -> None:
        rid = str(rec_dict.get("id") or "").strip()
        if not rid:
            return
        copy_rec = dict(rec_dict)
        self._ephemeral_records[rid] = copy_rec
        self._ephemeral_records.move_to_end(rid)
        while len(self._ephemeral_records) > 64:
            self._ephemeral_records.popitem(last=False)

    def _log_guard_rejection(
        self,
        tool_name: str,
        inp_dict: Mapping[str, Any],
        reason: str,
        *,
        parent_run_id: str,
    ) -> None:
        try:
            ver = __version__
            if self.registry.has(tool_name):
                ver = self.registry.get(tool_name).manifest.version
            log_rec = ExecutionLogRecord(
                run_id=f"guard_{uuid.uuid4().hex[:12]}",
                parent_run_id=parent_run_id,
                timestamp_utc=datetime.now(UTC).isoformat().replace("+00:00", "Z"),
                surface="fred",
                tool_id=tool_name or "unknown",
                tool_version=ver,
                status="validation_error",
                duration_ms=0.0,
                input_summary=redact_secrets(dict(inp_dict)),
                effective_settings={},
                settings_sha256="",
                output_summary={"error": reason},
                error_code="AgentGuardBlocked",
            )
            self.recorder.log_store.append(log_rec)
        except Exception:
            pass

    def _load_fred_guard_settings(self) -> tuple[int, float]:
        max_thinking_chars = 32_000
        stall_timeout_s = 45.0
        try:
            from nuklain.ui_config import load_ui_config

            fg = load_ui_config(self.workspace_root).fred_guards
            max_thinking_chars = int(fg.max_thinking_chars)
            stall_timeout_s = float(fg.chunk_stall_timeout_s)
        except Exception:
            pass
        if self.chunk_stall_timeout_s is not None:
            stall_timeout_s = float(self.chunk_stall_timeout_s)
        return max_thinking_chars, stall_timeout_s

    def _load_max_context_tokens(self) -> int:
        try:
            from nuklain.ui_config import load_ui_config

            return max(2048, int(load_ui_config(self.workspace_root).fred_guards.max_context_tokens))
        except Exception:
            return 48_000

    def _get_client(self, profile: LLMProfile | None = None) -> Any:
        if self._explicit_client is not None:
            return self._explicit_client

        active_profile = profile or self.profile
        resolved_key = self._explicit_api_key or resolve_api_key(
            active_profile,
            allow_local_placeholder=True,
        )
        if not resolved_key:
            raise MissingAPIKeyError(
                f"No API key found for profile `{active_profile.name}`. "
                f"Set environment variable `{active_profile.api_key_env}` or store it in OS keyring."
            )
        return AsyncOpenAI(
            api_key=resolved_key,
            base_url=active_profile.base_url,
            timeout=active_profile.timeout_s,
            default_headers=active_profile.extra_headers or None,
            http_client=cast(Any, self._http_client),
        )

    def reset(self) -> None:
        """Clear accumulated conversation messages while retaining checkpoints."""
        self._messages.clear()

    def checkpoint(
        self,
        targets: Sequence[SequenceRecord | Path],
        *,
        label: str = "",
    ) -> str:
        """Capture a reversible pre-prompt checkpoint for records or `.nkl` paths."""
        cp_id = f"cp_{uuid.uuid4().hex[:12]}"
        items: list[ConstructCheckpoint] = []
        for target in targets:
            if isinstance(target, Path):
                rec = load_nkl(target)
                items.append(
                    ConstructCheckpoint(
                        record_id=rec.id,
                        target_op_id=rec.head_op,
                        record_path=str(target),
                        snapshot=rec.model_copy(deep=True),
                    )
                )
            else:
                items.append(
                    ConstructCheckpoint(
                        record_id=target.id,
                        target_op_id=target.head_op,
                        snapshot=target.model_copy(deep=True),
                    )
                )
        self._checkpoints.append(FredCheckpoint(checkpoint_id=cp_id, label=label, constructs=items))
        return cp_id

    def revert(
        self,
        checkpoint_id: str | None = None,
        *,
        current_records: Mapping[str, SequenceRecord] | None = None,
    ) -> list[SequenceRecord]:
        """Revert constructs back to the specified (or latest) checkpoint via DAG checkout."""
        if not self._checkpoints:
            raise KeyError("No checkpoints available to revert.")
        if checkpoint_id is None:
            cp = self._checkpoints.pop()
        else:
            idx = next(
                (i for i, item in enumerate(self._checkpoints) if item.checkpoint_id == checkpoint_id),
                None,
            )
            if idx is None:
                raise KeyError(f"Unknown checkpoint `{checkpoint_id}`.")
            cp = self._checkpoints.pop(idx)

        restored_list: list[SequenceRecord] = []
        for item in cp.constructs:
            current: SequenceRecord | None = None
            if current_records is not None and item.record_id in current_records:
                current = current_records[item.record_id]
            elif item.record_path is not None and Path(item.record_path).is_file():
                current = load_nkl(Path(item.record_path))
            elif item.snapshot is not None:
                current = item.snapshot

            if current is None:
                raise RuntimeError(f"Cannot locate current state for `{item.record_id}`.")

            restored = revert_record(
                current,
                item.target_op_id,
                fallback_snapshot=item.snapshot,
            )
            if item.record_path is not None:
                save_nkl(restored, Path(item.record_path))
            restored_list.append(restored)
        return restored_list

    def _dispatch_tool(
        self,
        tool_name: str,
        raw_args: dict[str, Any],
        *,
        parent_run_id: str,
        active_context: WorkspaceContext | None = None,
    ) -> tuple[Literal["ok", "warning", "error"], dict[str, Any] | None, str | None]:
        """Execute a mounted tool or `read_tool_docs`, returning status and serialized result."""
        if tool_name == "read_tool_docs":
            tid = str(raw_args.get("tool_id") or "")
            try:
                docs_md = self.registry.read_docs(tid)
                return "ok", {"tool_id": tid, "docs": docs_md}, None
            except Exception as exc:
                return "error", None, str(exc)

        if tool_name == "load_skill":
            sid = str(raw_args.get("skill_id") or "").strip()
            try:
                skill = SkillRegistry.discover(workspace_root=self.workspace_root).get(sid)
                return (
                    "ok",
                    {
                        "skill_id": skill.skill_id,
                        "name": skill.name,
                        "description": skill.description,
                        "triggers": list(skill.triggers),
                        "instructions": skill.body,
                    },
                    None,
                )
            except Exception as exc:
                return "error", None, str(exc)

        spec = self.registry.get(tool_name) if self.registry.has(tool_name) else None
        from nuklain.daemon.construct_resolver import (
            extract_ephemeral_records_from_output,
            merge_additive_record_edits,
            normalize_agent_tool_args,
            resolve_construct_inputs,
            sanitize_sequence_record_dict,
        )

        inp_dict, settings_overrides, _norm_notes = normalize_agent_tool_args(
            tool_name,
            raw_args,
            spec=spec,
        )

        guard_err = validate_agent_tool_call_guards(
            tool_name,
            inp_dict,
            workspace_root=self.workspace_root,
        )
        if guard_err is not None:
            self._log_guard_rejection(tool_name, inp_dict, guard_err, parent_run_id=parent_run_id)
            return "error", None, guard_err

        try:
            open_map = active_context.open_records if active_context is not None else {}
            active_cid = active_context.active_construct_id if active_context is not None else None
            inp_dict, _resolve_notes = resolve_construct_inputs(
                tool_name,
                inp_dict,
                open_map,
                active_construct_id=active_cid,
                workspace_root=self.workspace_root,
                ephemeral_records=self._ephemeral_records,
            )
            if active_context is not None:
                if (
                    tool_name == "seq_inspect"
                    and inp_dict.get("record") is None
                    and not inp_dict.get("input_path")
                    and not inp_dict.get("sequence")
                    and active_context.active_construct_id
                    and active_context.active_construct_id in active_context.open_records
                ):
                    inp_dict["record"] = sanitize_sequence_record_dict(
                        active_context.open_records[active_context.active_construct_id]
                    )
                if (
                    tool_name == "seq_inspect"
                    and inp_dict.get("action") == "inspect_selection"
                    and active_context.selection is not None
                ):
                    if inp_dict.get("start") is None:
                        inp_dict["start"] = active_context.selection[0]
                    if inp_dict.get("end") is None:
                        inp_dict["end"] = active_context.selection[1]
                    if inp_dict.get("strand") is None and active_context.selection_strand is not None:
                        inp_dict["strand"] = active_context.selection_strand
        except Exception as exc:
            self._log_guard_rejection(
                tool_name, inp_dict, f"{type(exc).__name__}: {exc}", parent_run_id=parent_run_id
            )
            return "error", None, f"{type(exc).__name__}: {exc}"

        ctx = ActionContext(
            workspace_root=self.workspace_root,
            surface="fred",
            parent_run_id=parent_run_id,
        )
        try:
            res = self.recorder.run_tool(
                tool_name,
                inp_dict,
                settings_overrides=settings_overrides,
                ctx=ctx,
                registry=self.registry,
            )
            dumped = res.model_dump(mode="json")
            out_obj = dumped.get("output")
            if isinstance(out_obj, Mapping):
                for eph_rec in extract_ephemeral_records_from_output(out_obj):
                    self._cache_ephemeral_record(eph_rec)
                out_rec = out_obj.get("record")
                is_transient_slice = tool_name == "seq_edit" and str(inp_dict.get("operation") or "") == "slice"
                if (
                    active_context is not None
                    and isinstance(out_rec, Mapping)
                    and isinstance(out_rec.get("id"), str)
                    and not is_transient_slice
                ):
                    rec_id = str(out_rec["id"])
                    if rec_id in active_context.open_records:
                        merged = merge_additive_record_edits(
                            active_context.open_records[rec_id],
                            out_rec,
                            tool_name=tool_name,
                            operation=str(inp_dict.get("operation") or "") or None,
                        )
                        active_context.open_records[rec_id] = merged
                        dumped["output"]["record"] = merged
                    elif tool_name in {"ligation", "gibson", "golden_gate", "soe_pcr"} or (
                        tool_name == "ui_control"
                    ):
                        active_context.open_records[rec_id] = dict(out_rec)
            status: Literal["ok", "warning", "error"] = res.status
            return status, dumped, None
        except Exception as exc:
            return "error", None, f"{type(exc).__name__}: {exc}"

    async def stream_turn(
        self,
        user_prompt: str,
        *,
        context: WorkspaceContext | None = None,
        checkpoint_targets: Sequence[SequenceRecord | Path] | None = None,
        cancel_event: asyncio.Event | None = None,
        max_steps: int | None = None,
        agent_name: str | None = None,
        daemon_url: str | None = None,
        mcp_url: str | None = None,
        daemon_token: str | None = None,
        thinking_mode: ThinkingMode | None = None,
    ) -> AsyncIterator[FredEvent]:
        """Stream typed `FredEvent`s for one multi-step copilot or delegated CLI agent turn."""
        checkpoint_id = (
            self.checkpoint(checkpoint_targets, label="pre_turn")
            if checkpoint_targets
            else None
        )
        turn_parent_id = f"fred_{uuid.uuid4().hex[:12]}"
        active_context = context or hydrate_workspace_context(workspace_root=self.workspace_root)
        active_profile = self.profile
        eff_thinking_mode: ThinkingMode = thinking_mode or active_profile.thinking_mode
        extra_instructions = ""

        if agent_name is not None:
            from nuklain.agents import (
                AgentAuthRequired,
                AgentRegistry,
                CliAgentRunner,
                CliStreamEvent,
                parse_cli_ndjson_line,
                strip_ansi_and_tui,
            )

            agent_reg = AgentRegistry.discover(workspace_root=self.workspace_root)
            defn = agent_reg.get(agent_name)
            if defn.manifest.driver == "cli_agent":
                runner = CliAgentRunner()
                resolved_daemon = daemon_url or os.environ.get("NUKLAIN_DAEMON_URL")
                resolved_mcp = mcp_url or os.environ.get("NUKLAIN_MCP_URL")
                resolved_token = daemon_token or os.environ.get("NUKLAIN_DAEMON_TOKEN")
                cli_prompt = (
                    _format_cli_workspace_context(
                        active_context,
                        self.workspace_root,
                        user_prompt,
                    )
                    if defn.manifest.sandbox == "bwrap"
                    else user_prompt
                )
                cli_lines: list[str] = []
                cli_stderr: list[str] = []
                cli_tool_count = 0
                cli_saw_text_delta = False
                cli_result: Any = None
                try:
                    async for item in runner.stream(
                        defn,
                        cli_prompt,
                        workspace_root=self.workspace_root,
                        daemon_url=resolved_daemon,
                        mcp_url=resolved_mcp,
                        daemon_token=resolved_token,
                        cancel_event=cancel_event,
                        env_overrides={"NUKLAIN_THINKING_MODE": eff_thinking_mode},
                    ):
                        if isinstance(item, CliStreamEvent):
                            if item.stream == "stderr":
                                clean_err = strip_ansi_and_tui(item.line)
                                if clean_err:
                                    cli_stderr.append(clean_err)
                                    yield ThinkingDeltaEvent(delta=f"[stderr] {clean_err}\n", step=1)
                                continue

                            parsed_events = parse_cli_ndjson_line(
                                item.line,
                                call_counter=cli_tool_count + 1,
                            )
                            if parsed_events is not None:
                                for parsed_ev in parsed_events:
                                    kind = parsed_ev.get("kind")
                                    if kind == "ignore":
                                        continue
                                    if kind == "auth_required":
                                        detail = str(
                                            parsed_ev.get("detail")
                                            or "Authentication required."
                                        )
                                        raise AgentAuthRequired(
                                            f"Agent `{agent_name}` requires authentication: {detail}. "
                                            f"Run `nkl agent doctor {agent_name}` for setup steps."
                                        )
                                    if kind == "reasoning":
                                        r_txt = str(parsed_ev.get("text") or "")
                                        if r_txt:
                                            yield ReasoningDeltaEvent(text=r_txt, step=1)
                                    elif kind == "tool_start":
                                        cli_tool_count += 1
                                        t_args = parsed_ev.get("arguments")
                                        yield ToolCallStartedEvent(
                                            call_id=str(
                                                parsed_ev.get("call_id") or f"cli_{cli_tool_count}"
                                            ),
                                            tool_id=str(parsed_ev.get("tool_id") or "mcp_tool"),
                                            arguments=redact_secrets(
                                                dict(t_args) if isinstance(t_args, Mapping) else {}
                                            ),
                                            step=1,
                                        )
                                    elif kind == "tool_end":
                                        t_res = parsed_ev.get("result")
                                        st_raw = str(parsed_ev.get("status") or "ok")
                                        st_val: Literal["ok", "warning", "error"] = (
                                            "error"
                                            if st_raw == "error"
                                            else "warning"
                                            if st_raw == "warning"
                                            else "ok"
                                        )
                                        yield ToolCallFinishedEvent(
                                            call_id=str(
                                                parsed_ev.get("call_id") or f"cli_{cli_tool_count}"
                                            ),
                                            tool_id=str(parsed_ev.get("tool_id") or "mcp_tool"),
                                            status=st_val,
                                            duration_ms=float(parsed_ev.get("duration_ms") or 0.0),
                                            result=dict(t_res) if isinstance(t_res, Mapping) else None,
                                            error=(
                                                str(parsed_ev["error"])
                                                if parsed_ev.get("error") is not None
                                                else None
                                            ),
                                            step=1,
                                        )
                                    elif kind == "error":
                                        e_txt = strip_ansi_and_tui(
                                            str(parsed_ev.get("detail") or "")
                                        )
                                        if e_txt:
                                            cli_stderr.append(e_txt)
                                            yield ThinkingDeltaEvent(
                                                delta=f"[error] {e_txt}\n",
                                                step=1,
                                            )
                                    elif kind == "text":
                                        txt = strip_ansi_and_tui(str(parsed_ev.get("delta") or ""))
                                        if txt:
                                            cli_saw_text_delta = True
                                            cli_lines.append(txt)
                                            delta_txt = txt if txt.endswith("\n") else f"{txt}\n"
                                            yield ThinkingDeltaEvent(delta=delta_txt, step=1)
                                    elif kind == "result_text" and not cli_saw_text_delta:
                                        txt = strip_ansi_and_tui(str(parsed_ev.get("text") or ""))
                                        if txt:
                                            cli_lines.append(txt)
                                            delta_txt = txt if txt.endswith("\n") else f"{txt}\n"
                                            yield ThinkingDeltaEvent(delta=delta_txt, step=1)
                                continue

                            clean_line = strip_ansi_and_tui(item.line)
                            cli_lines.append(clean_line)
                            yield ThinkingDeltaEvent(delta=f"{clean_line}\n", step=1)
                        else:
                            cli_result = item
                except Exception as exc:
                    _record_fred_crash(
                        exc,
                        component=f"fred.cli_agent.{agent_name}",
                        workspace_root=self.workspace_root,
                    )
                    raise

                if cli_result is not None and cli_result.cancelled:
                    cli_final = "\n".join(cli_lines).strip() or "Cancelled."
                elif cli_result is not None and cli_result.timed_out:
                    cli_final = (
                        "\n".join(cli_lines).strip()
                        or f"CLI agent `{agent_name}` timed out after {defn.manifest.timeout_s}s."
                    )
                else:
                    cli_final = "\n".join(cli_lines).strip() or "\n".join(cli_stderr).strip()
                yield AssistantDoneEvent(
                    content=cli_final,
                    steps=1,
                    tool_calls_count=cli_tool_count,
                    checkpoint_id=checkpoint_id,
                )
                return

            if defn.manifest.profile:
                active_profile = load_llm_profile(
                    defn.manifest.profile,
                    workspace_root=self.workspace_root,
                    thinking_mode=thinking_mode,
                )
            if defn.instructions_markdown:
                extra_instructions = f"\n\n{defn.instructions_markdown.strip()}"

        base_prompt = load_fred_system_prompt(self.workspace_root) + extra_instructions
        system_prompt = build_system_message(
            base_prompt,
            active_context,
            [spec.manifest.id for spec in self.registry.list_tools()],
        )
        openai_tools = build_openai_tools(self.registry, compact=True)

        if not self._messages:
            self._messages.append({"role": "system", "content": system_prompt})
        else:
            self._messages[0] = {"role": "system", "content": system_prompt}
        self._messages.append({"role": "user", "content": user_prompt})

        client = self._get_client(active_profile)
        step_limit = max_steps or active_profile.max_steps
        tool_calls_count = 0
        final_text = ""
        steps_taken = 0
        guard_max_thinking_chars, stall_timeout_s = self._load_fred_guard_settings()
        model_ctx_limit = self._load_max_context_tokens()
        history_compacted = False
        last_clamped_max_tokens: int | None = None
        hit_max_steps_with_tools = False
        loop_guard_reason: str | None = None
        stall_reason: str | None = None
        breaker_tripped_msg: str | None = None
        tool_outcomes: list[dict[str, Any]] = []
        turn_mutations: list[dict[str, Any]] = []
        error_breaker = RepeatErrorBreaker(max_identical_errors=2)
        cycle_guard = ToolCycleGuard()

        def _log_turn(stop_reason: str, *, error: str | None = None) -> None:
            payload: dict[str, Any] = {
                "timestamp_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
                "turn_id": turn_parent_id,
                "profile": active_profile.name,
                "model": active_profile.model,
                "agent_name": agent_name,
                "user_prompt_preview": user_prompt[:200],
                "messages_count": len(self._messages),
                "history_compacted": history_compacted,
                "clamped_max_tokens": last_clamped_max_tokens,
                "steps_taken": steps_taken,
                "tool_calls_count": tool_calls_count,
                "stop_reason": stop_reason,
                "final_text_preview": final_text[:240],
            }
            if error is not None:
                payload["error"] = error
            _record_fred_turn(self.workspace_root, payload)

        for step in range(1, step_limit + 1):
            if cancel_event is not None and cancel_event.is_set():
                final_text = final_text or "Cancelled."
                break
            steps_taken = step

            compacted_msgs, did_compact = compact_conversation_history(
                self._messages,
                tools=openai_tools,
                model_ctx_limit=model_ctx_limit,
                min_output_tokens=4096,
            )
            if did_compact:
                self._messages = compacted_msgs
                history_compacted = True

            clamped_max_tokens = clamp_completion_max_tokens(
                active_profile.max_tokens,
                self._messages,
                openai_tools,
                model_ctx_limit=model_ctx_limit,
            )
            last_clamped_max_tokens = clamped_max_tokens

            force_no_think_retry = False
            while True:
                create_kwargs = _build_completion_kwargs(
                    active_profile,
                    messages=list(self._messages),
                    max_tokens=clamped_max_tokens,
                    tools=openai_tools,
                    is_synthesis=False,
                    step=step,
                    user_prompt=user_prompt,
                    thinking_mode=thinking_mode,
                    force_disable_thinking=force_no_think_retry,
                    strip_thinking_budget=self._strip_thinking_budget,
                )
                try:
                    response = await _await_with_cancel(
                        client.chat.completions.create(**create_kwargs),
                        cancel_event,
                        timeout_s=stall_timeout_s,
                    )
                except Exception as exc:
                    err_low = str(exc).lower()
                    if (
                        not self._strip_thinking_budget
                        and isinstance(create_kwargs.get("extra_body"), Mapping)
                        and "thinking_token_budget" in create_kwargs["extra_body"]
                        and ("400" in err_low or "thinking_token_budget" in err_low or "extra" in err_low or "bad request" in err_low)
                    ):
                        self._strip_thinking_budget = True
                        continue
                    _record_fred_crash(
                        exc,
                        component="fred.stream_turn",
                        workspace_root=self.workspace_root,
                        extra={"step": step, "model": active_profile.model},
                    )
                    _log_turn("exception", error=f"{type(exc).__name__}: {exc}")
                    raise

                if response is _CANCEL_SENTINEL:
                    final_text = final_text or "Cancelled."
                    break
                if response is _STALL_TIMEOUT_SENTINEL:
                    stall_reason = (
                        f"Chunk stream stalled creating completion after {stall_timeout_s:.1f}s."
                    )
                    break

                visible_chunks: list[str] = []
                assembled_calls: dict[int, dict[str, str]] = {}
                splitter = _ThinkStreamSplitter()
                reasoning_guard = ReasoningLoopGuard(
                    max_thinking_chars=guard_max_thinking_chars,
                    jaccard_consecutive=4,
                )
                visible_guard = ReasoningLoopGuard(max_thinking_chars=guard_max_thinking_chars)
                loop_guard_reason = None

                try:
                    if hasattr(response, "__aiter__"):
                        stream_iter = response.__aiter__()
                        while True:
                            if cancel_event is not None and cancel_event.is_set():
                                break
                            try:
                                chunk = await _await_with_cancel(
                                    stream_iter.__anext__(),
                                    cancel_event,
                                    timeout_s=stall_timeout_s,
                                )
                            except StopAsyncIteration:
                                break
                            if chunk is _CANCEL_SENTINEL:
                                break
                            if chunk is _STALL_TIMEOUT_SENTINEL:
                                stall_reason = (
                                    f"Chunk stream stalled after {stall_timeout_s:.1f}s without data."
                                )
                                break
                            reasoning_delta, content_delta, tc_deltas = _extract_chunk_parts(chunk)
                            if reasoning_delta:
                                yield ReasoningDeltaEvent(text=reasoning_delta, step=step)
                                trip = reasoning_guard.feed(reasoning_delta)
                                if trip is not None:
                                    loop_guard_reason = trip
                                    break
                            if content_delta:
                                r_parts, v_parts = splitter.feed(content_delta)
                                for r_part in r_parts:
                                    yield ReasoningDeltaEvent(text=r_part, step=step)
                                    trip = reasoning_guard.feed(r_part)
                                    if trip is not None:
                                        loop_guard_reason = trip
                                        break
                                if loop_guard_reason is not None:
                                    break
                                for v_part in v_parts:
                                    visible_chunks.append(v_part)
                                    yield ThinkingDeltaEvent(delta=v_part, step=step)
                                    v_trip = visible_guard.feed(v_part)
                                    if v_trip is not None:
                                        loop_guard_reason = v_trip
                                        break
                                if loop_guard_reason is not None:
                                    break
                            if tc_deltas:
                                for tc in tc_deltas:
                                    idx = int(getattr(tc, "index", 0) or 0)
                                    entry = assembled_calls.setdefault(
                                        idx,
                                        {"id": "", "name": "", "arguments": ""},
                                    )
                                    tc_id = getattr(tc, "id", None)
                                    if isinstance(tc_id, str) and tc_id:
                                        entry["id"] = tc_id
                                    fn = getattr(tc, "function", None)
                                    if fn is not None:
                                        fn_name = getattr(fn, "name", None)
                                        if isinstance(fn_name, str) and fn_name:
                                            entry["name"] += fn_name
                                        fn_args = getattr(fn, "arguments", None)
                                        if isinstance(fn_args, str) and fn_args:
                                            entry["arguments"] += fn_args
                    else:
                        reasoning_msg, content_msg, full_calls = _extract_chunk_parts(response)
                        if reasoning_msg:
                            yield ReasoningDeltaEvent(text=reasoning_msg, step=step)
                            trip = reasoning_guard.feed(reasoning_msg)
                            if trip is not None:
                                loop_guard_reason = trip
                        if loop_guard_reason is None and content_msg:
                            r_parts, v_parts = splitter.feed(content_msg)
                            for r_part in r_parts:
                                yield ReasoningDeltaEvent(text=r_part, step=step)
                                trip = reasoning_guard.feed(r_part)
                                if trip is not None:
                                    loop_guard_reason = trip
                                    break
                            if loop_guard_reason is None:
                                for v_part in v_parts:
                                    visible_chunks.append(v_part)
                                    yield ThinkingDeltaEvent(delta=v_part, step=step)
                                    v_trip = visible_guard.feed(v_part)
                                    if v_trip is not None:
                                        loop_guard_reason = v_trip
                                        break
                        if loop_guard_reason is None and full_calls:
                            for idx, tc in enumerate(full_calls):
                                fn = getattr(tc, "function", None)
                                assembled_calls[idx] = {
                                    "id": str(getattr(tc, "id", f"call_{step}_{idx}")),
                                    "name": str(getattr(fn, "name", "")),
                                    "arguments": str(getattr(fn, "arguments", "{}")),
                                }
                except Exception as exc:
                    _record_fred_crash(
                        exc,
                        component="fred.stream_turn",
                        workspace_root=self.workspace_root,
                        extra={"step": step, "model": active_profile.model},
                    )
                    _log_turn("exception", error=f"{type(exc).__name__}: {exc}")
                    await _close_stream_response(response)
                    raise
                finally:
                    if (
                        (cancel_event is not None and cancel_event.is_set())
                        or loop_guard_reason is not None
                        or stall_reason is not None
                    ):
                        await _close_stream_response(response)

                if cancel_event is not None and cancel_event.is_set():
                    break

                thinking_was_enabled = bool(
                    isinstance(create_kwargs.get("extra_body"), Mapping)
                    and isinstance(create_kwargs["extra_body"].get("chat_template_kwargs"), Mapping)
                    and create_kwargs["extra_body"]["chat_template_kwargs"].get("enable_thinking") is True
                )
                if (
                    loop_guard_reason is not None
                    and not visible_chunks
                    and not assembled_calls
                    and not force_no_think_retry
                    and thinking_was_enabled
                ):
                    force_no_think_retry = True
                    loop_guard_reason = None
                    continue
                break

            if response is _CANCEL_SENTINEL or (cancel_event is not None and cancel_event.is_set()):
                final_text = final_text or "Cancelled."
                break
            if stall_reason is not None or loop_guard_reason is not None:
                final_text = ""
                break

            r_tail, v_tail = splitter.flush()
            for r_part in r_tail:
                yield ReasoningDeltaEvent(text=r_part, step=step)
                trip = reasoning_guard.feed(r_part)
                if trip is not None:
                    loop_guard_reason = trip
                    break
            if loop_guard_reason is not None:
                final_text = ""
                break
            for v_part in v_tail:
                visible_chunks.append(v_part)
                yield ThinkingDeltaEvent(delta=v_part, step=step)
                v_trip = visible_guard.feed(v_part)
                if v_trip is not None:
                    loop_guard_reason = v_trip
                    break
            if loop_guard_reason is not None:
                final_text = ""
                break

            step_text = "".join(visible_chunks)
            if not assembled_calls:
                final_text = step_text
                if final_text.strip():
                    self._messages.append({"role": "assistant", "content": final_text})
                break

            assistant_tool_calls = []
            ordered_indices = sorted(assembled_calls)
            for idx in ordered_indices:
                call = assembled_calls[idx]
                call_id = call["id"] or f"call_{step}_{idx}"
                assistant_tool_calls.append(
                    {
                        "id": call_id,
                        "type": "function",
                        "function": {
                            "name": call["name"],
                            "arguments": call["arguments"] or "{}",
                        },
                    }
                )
            self._messages.append(
                {
                    "role": "assistant",
                    "content": step_text or None,
                    "tool_calls": assistant_tool_calls,
                }
            )

            for idx in ordered_indices:
                if cancel_event is not None and cancel_event.is_set():
                    break
                call = assembled_calls[idx]
                call_id = call["id"] or f"call_{step}_{idx}"
                tool_name = call["name"]
                raw_args_str = call["arguments"] or "{}"
                try:
                    args_dict = parse_fenced_tool_arguments(raw_args_str)
                except json.JSONDecodeError as exc:
                    args_dict = {}
                    yield ToolCallStartedEvent(
                        call_id=call_id,
                        tool_id=tool_name,
                        arguments={},
                        step=step,
                    )
                    json_err_msg = f"Invalid JSON tool arguments: {exc}"
                    breaker_msg = error_breaker.record_error(tool_name, json_err_msg, step=step)
                    reported_err = breaker_msg or json_err_msg
                    yield ToolCallFinishedEvent(
                        call_id=call_id,
                        tool_id=tool_name,
                        status="error",
                        duration_ms=0.0,
                        error=reported_err,
                        step=step,
                    )
                    tool_outcomes.append(
                        {"tool_id": tool_name, "status": "error", "error": reported_err}
                    )
                    self._messages.append(
                        {
                            "role": "tool",
                            "tool_call_id": call_id,
                            "content": canonical_json_dumps({"error": reported_err}),
                        }
                    )
                    if breaker_msg is not None:
                        breaker_tripped_msg = breaker_msg
                        break
                    continue

                tool_calls_count += 1
                yield ToolCallStartedEvent(
                    call_id=call_id,
                    tool_id=tool_name,
                    arguments=redact_secrets(args_dict),
                    step=step,
                )
                t0 = time.perf_counter()
                disp_res = await _await_with_cancel(
                    asyncio.to_thread(
                        self._dispatch_tool,
                        tool_name,
                        args_dict,
                        parent_run_id=turn_parent_id,
                        active_context=active_context,
                    ),
                    cancel_event,
                )
                if disp_res is _CANCEL_SENTINEL:
                    break
                status, result_payload, err_msg = disp_res
                elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 3)

                cycle_hint_msg: str | None = None
                if status == "error":
                    breaker_msg = error_breaker.record_error(
                        tool_name,
                        err_msg or "Tool execution failed",
                        step=step,
                    )
                    if breaker_msg is not None:
                        err_msg = breaker_msg
                        breaker_tripped_msg = breaker_msg
                else:
                    error_breaker.record_success(tool_name)
                    c_action, c_msg = cycle_guard.record_call(tool_name, args_dict)
                    if c_action == "hint" and c_msg is not None:
                        cycle_hint_msg = c_msg
                    elif c_action == "break" and c_msg is not None:
                        breaker_tripped_msg = c_msg

                yield ToolCallFinishedEvent(
                    call_id=call_id,
                    tool_id=tool_name,
                    status=status,
                    duration_ms=elapsed_ms,
                    result=result_payload,
                    error=err_msg,
                    step=step,
                )

                out_obj = (
                    result_payload.get("output")
                    if isinstance(result_payload, Mapping)
                    else None
                )
                tool_summary = (
                    str(out_obj.get("summary") or "")
                    if isinstance(out_obj, Mapping)
                    else ""
                )
                tool_outcomes.append(
                    {
                        "tool_id": tool_name,
                        "status": status,
                        "error": err_msg,
                        "summary": tool_summary,
                    }
                )

                if status != "error" and tool_name == "ui_control" and isinstance(out_obj, Mapping):
                    rec_payload = out_obj.get("record")
                    if isinstance(rec_payload, Mapping) and isinstance(rec_payload.get("id"), str):
                        rec_id = str(rec_payload["id"])
                        active_context.open_records[rec_id] = dict(rec_payload)
                        summary_obj = _summarize_record_dict(rec_id, rec_payload)
                        existing_idx = next(
                            (
                                idx
                                for idx, item in enumerate(active_context.open_constructs)
                                if item.id == rec_id
                            ),
                            -1,
                        )
                        if existing_idx >= 0:
                            active_context.open_constructs[existing_idx] = summary_obj
                        else:
                            active_context.open_constructs.append(summary_obj)
                        active_context.active_construct_id = rec_id
                    ui_cmd = out_obj.get("ui_command")
                    if isinstance(ui_cmd, Mapping) and ui_cmd:
                        yield UICommandEvent(command=dict(ui_cmd), step=step)
                        if (
                            ui_cmd.get("action") == "select_construct"
                            and isinstance(ui_cmd.get("construct_id"), str)
                        ):
                            active_context.active_construct_id = str(ui_cmd["construct_id"])
                    ui_settings = out_obj.get("ui_settings")
                    if (
                        out_obj.get("action") == "update_settings"
                        and isinstance(ui_settings, Mapping)
                        and ui_settings
                    ):
                        yield UISettingsUpdatedEvent(settings=dict(ui_settings), step=step)

                if status != "error" and _is_mutating_tool_call(tool_name, args_dict):
                    child_tx = (
                        out_obj.get("tx_id")
                        if isinstance(out_obj, Mapping) and out_obj.get("tx_id")
                        else None
                    )
                    turn_mutations.append(
                        {
                            "tool_id": tool_name,
                            "status": status,
                            "tx_id": child_tx,
                            "summary": tool_summary or f"{tool_name} succeeded",
                        }
                    )

                if result_payload is not None:
                    compact_payload = compact_tool_result_for_llm(
                        tool_name,
                        result_payload,
                        workspace_root=self.workspace_root,
                    )
                    if cycle_hint_msg is not None:
                        compact_payload["guard_hint"] = cycle_hint_msg
                    tool_msg_content = canonical_json_dumps(compact_payload)
                else:
                    err_obj: dict[str, Any] = {"error": err_msg or "Tool execution failed"}
                    if cycle_hint_msg is not None:
                        err_obj["guard_hint"] = cycle_hint_msg
                    tool_msg_content = canonical_json_dumps(err_obj)
                self._messages.append(
                    {
                        "role": "tool",
                        "tool_call_id": call_id,
                        "content": tool_msg_content,
                    }
                )

                if breaker_tripped_msg is not None:
                    break

            if breaker_tripped_msg is not None:
                break
            if cancel_event is not None and cancel_event.is_set():
                break

            if step == step_limit:
                hit_max_steps_with_tools = True

        was_cancelled = cancel_event is not None and cancel_event.is_set()
        needs_synthesis = (
            hit_max_steps_with_tools
            or loop_guard_reason is not None
            or stall_reason is not None
            or breaker_tripped_msg is not None
            or not final_text.strip()
        )
        if not was_cancelled and needs_synthesis:
            synth_step = steps_taken + 1
            reason_prefix = loop_guard_reason or stall_reason or breaker_tripped_msg or ""
            synthesis_instruction = (
                f"{reason_prefix + ' ' if reason_prefix else ''}"
                "Tool-step budget reached, guard stopped execution, or response was empty. "
                "Do NOT call any tools. Using only the observed tool outputs, errors, and results "
                "above, provide a concise, accurate final synthesis covering results, "
                "created/updated artifacts, errors (if any), and next steps."
            )
            synth_messages = [*self._messages, {"role": "user", "content": synthesis_instruction}]
            synth_visible: list[str] = []
            synth_splitter = _ThinkStreamSplitter()
            synth_guard = ReasoningLoopGuard(max_thinking_chars=guard_max_thinking_chars)
            synth_visible_guard = ReasoningLoopGuard(max_thinking_chars=guard_max_thinking_chars)
            synth_loop_reason: str | None = None
            synth_stalled_reason: str | None = None
            synth_resp: Any = None
            try:
                synth_compacted, synth_did_compact = compact_conversation_history(
                    synth_messages,
                    tools=None,
                    model_ctx_limit=model_ctx_limit,
                    min_output_tokens=2048,
                )
                if synth_did_compact:
                    synth_messages = synth_compacted
                    history_compacted = True
                synth_max = clamp_completion_max_tokens(
                    active_profile.max_tokens,
                    synth_messages,
                    None,
                    model_ctx_limit=model_ctx_limit,
                )
                synth_kwargs = _build_completion_kwargs(
                    active_profile,
                    messages=synth_messages,
                    max_tokens=synth_max,
                    tools=None,
                    is_synthesis=True,
                    thinking_mode=thinking_mode,
                    strip_thinking_budget=self._strip_thinking_budget,
                )
                synth_resp = await _await_with_cancel(
                    client.chat.completions.create(**synth_kwargs),
                    cancel_event,
                    timeout_s=stall_timeout_s,
                )
                if synth_resp is _CANCEL_SENTINEL:
                    synth_resp = None
                elif synth_resp is _STALL_TIMEOUT_SENTINEL:
                    synth_resp = None
                    synth_stalled_reason = (
                        f"Synthesis chunk stream stalled after {stall_timeout_s:.1f}s."
                    )
                else:
                    steps_taken = synth_step
                    if hasattr(synth_resp, "__aiter__"):
                        synth_iter = synth_resp.__aiter__()
                        while True:
                            if cancel_event is not None and cancel_event.is_set():
                                break
                            try:
                                chunk = await _await_with_cancel(
                                    synth_iter.__anext__(),
                                    cancel_event,
                                    timeout_s=stall_timeout_s,
                                )
                            except StopAsyncIteration:
                                break
                            if chunk is _CANCEL_SENTINEL:
                                break
                            if chunk is _STALL_TIMEOUT_SENTINEL:
                                synth_stalled_reason = (
                                    f"Synthesis stream stalled after {stall_timeout_s:.1f}s without data."
                                )
                                break
                            r_delta, c_delta, _ = _extract_chunk_parts(chunk)
                            if r_delta:
                                yield ReasoningDeltaEvent(text=r_delta, step=synth_step)
                                s_trip = synth_guard.feed(r_delta)
                                if s_trip is not None:
                                    synth_loop_reason = s_trip
                                    break
                            if c_delta:
                                r_parts, v_parts = synth_splitter.feed(c_delta)
                                for r_part in r_parts:
                                    yield ReasoningDeltaEvent(text=r_part, step=synth_step)
                                    s_trip = synth_guard.feed(r_part)
                                    if s_trip is not None:
                                        synth_loop_reason = s_trip
                                        break
                                if synth_loop_reason is not None:
                                    break
                                for v_part in v_parts:
                                    synth_visible.append(v_part)
                                    yield ThinkingDeltaEvent(delta=v_part, step=synth_step)
                                    sv_trip = synth_visible_guard.feed(v_part)
                                    if sv_trip is not None:
                                        synth_loop_reason = sv_trip
                                        break
                                if synth_loop_reason is not None:
                                    break
                    else:
                        r_msg, c_msg, _ = _extract_chunk_parts(synth_resp)
                        if r_msg:
                            yield ReasoningDeltaEvent(text=r_msg, step=synth_step)
                            s_trip = synth_guard.feed(r_msg)
                            if s_trip is not None:
                                synth_loop_reason = s_trip
                        if synth_loop_reason is None and c_msg:
                            r_parts, v_parts = synth_splitter.feed(c_msg)
                            for r_part in r_parts:
                                yield ReasoningDeltaEvent(text=r_part, step=synth_step)
                                s_trip = synth_guard.feed(r_part)
                                if s_trip is not None:
                                    synth_loop_reason = s_trip
                                    break
                            if synth_loop_reason is None:
                                for v_part in v_parts:
                                    synth_visible.append(v_part)
                                    yield ThinkingDeltaEvent(delta=v_part, step=synth_step)
                                    sv_trip = synth_visible_guard.feed(v_part)
                                    if sv_trip is not None:
                                        synth_loop_reason = sv_trip
                                        break
                    if synth_loop_reason is None and synth_stalled_reason is None:
                        r_tail, v_tail = synth_splitter.flush()
                        for r_part in r_tail:
                            yield ReasoningDeltaEvent(text=r_part, step=synth_step)
                            s_trip = synth_guard.feed(r_part)
                            if s_trip is not None:
                                synth_loop_reason = s_trip
                                break
                        if synth_loop_reason is None:
                            for v_part in v_tail:
                                synth_visible.append(v_part)
                                yield ThinkingDeltaEvent(delta=v_part, step=synth_step)
                                sv_trip = synth_visible_guard.feed(v_part)
                                if sv_trip is not None:
                                    synth_loop_reason = sv_trip
                                    break
            except Exception as exc:
                _record_fred_crash(
                    exc,
                    component="fred.synthesis",
                    workspace_root=self.workspace_root,
                    extra={"step": synth_step, "model": active_profile.model},
                )
            finally:
                if synth_resp is not None and (
                    (cancel_event is not None and cancel_event.is_set())
                    or synth_loop_reason is not None
                    or synth_stalled_reason is not None
                ):
                    await _close_stream_response(synth_resp)

            if cancel_event is None or not cancel_event.is_set():
                abort_note = synth_loop_reason or synth_stalled_reason or stall_reason or loop_guard_reason or breaker_tripped_msg
                synth_text = "".join(synth_visible).strip()
                if synth_loop_reason is not None or synth_stalled_reason is not None or not synth_text:
                    final_text = _fallback_synthesis_text(
                        tool_outcomes,
                        extra_note=abort_note,
                    )
                    yield ThinkingDeltaEvent(delta=f"\n{final_text}", step=steps_taken or 1)
                else:
                    final_text = synth_text
                self._messages.append({"role": "assistant", "content": final_text})

        was_cancelled = cancel_event is not None and cancel_event.is_set()
        if was_cancelled:
            _log_turn("cancelled")
            return

        tx_id: str | None = None
        if not was_cancelled and turn_mutations:
            summary_str = "; ".join(m["summary"] for m in turn_mutations[:3])
            tx_id = _record_turn_in_journal(
                active_context,
                workspace_root=self.workspace_root,
                mutations=turn_mutations,
                checkpoint_id=checkpoint_id,
                summary=summary_str or f"Fred turn ({tool_calls_count} tool calls)",
            )
            if tx_id:
                yield JournalTxEvent(
                    tx_id=tx_id,
                    summary=summary_str or f"Fred turn ({tool_calls_count} tool calls)",
                    actor="fred",
                )

        if breaker_tripped_msg is not None:
            turn_stop_reason = "error_breaker"
        elif stall_reason is not None:
            turn_stop_reason = "stall_timeout"
        elif loop_guard_reason is not None:
            turn_stop_reason = "loop_guard"
        elif hit_max_steps_with_tools:
            turn_stop_reason = "max_steps"
        elif not final_text.strip():
            turn_stop_reason = "empty_response"
        else:
            turn_stop_reason = "ok"
        _log_turn(turn_stop_reason)

        yield AssistantDoneEvent(
            content=final_text,
            steps=steps_taken,
            tool_calls_count=tool_calls_count,
            checkpoint_id=checkpoint_id,
            tx_id=tx_id,
        )

    async def run(
        self,
        user_prompt: str,
        *,
        context: WorkspaceContext | None = None,
        checkpoint_targets: Sequence[SequenceRecord | Path] | None = None,
        cancel_event: asyncio.Event | None = None,
        max_steps: int | None = None,
        agent_name: str | None = None,
        daemon_url: str | None = None,
        mcp_url: str | None = None,
        daemon_token: str | None = None,
        thinking_mode: ThinkingMode | None = None,
    ) -> tuple[AssistantDoneEvent, list[FredEvent]]:
        """Run a full Fred turn to completion and return `(done_event, all_events)`."""
        events: list[FredEvent] = []
        done: AssistantDoneEvent | None = None
        async for ev in self.stream_turn(
            user_prompt,
            context=context,
            checkpoint_targets=checkpoint_targets,
            cancel_event=cancel_event,
            max_steps=max_steps,
            agent_name=agent_name,
            daemon_url=daemon_url,
            mcp_url=mcp_url,
            daemon_token=daemon_token,
            thinking_mode=thinking_mode,
        ):
            events.append(ev)
            if isinstance(ev, AssistantDoneEvent):
                done = ev
        if done is None:
            done = AssistantDoneEvent(content="", steps=0, tool_calls_count=0)
        return done, events
