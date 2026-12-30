"""Subprocess execution runner (`bwrap` or `direct`) and NDJSON parsers for CLI agents.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import os
import re
import shlex
import signal
import sys
import time
from collections.abc import AsyncIterator, Callable, Mapping, Sequence
from contextlib import suppress
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.agents.schema import AgentDefinition, resolve_cli_binary
from nuklain.identity import find_repo_root
from nuklain.resources import get_bundled_data_root

_ANSI_CSI_OSC_RE = re.compile(r"\x1b(?:\][^\x07\x1b]*(?:\x07|\x1b\\)|\[[0-9;?]*[ -/]*[@-~]|[@-Z\\-_])")
_TUI_BOX_LINE_RE = re.compile(r"^[\s╭╮╰╯│─┌┐└┘├┤┬┴┼━┃┏┓┗┛═║╔╗╚╝]+$")
_AUTH_PROMPT_RE = re.compile(
    r"(?:please\s+log\s*in|visit\s+https?://\S+|open\s+(?:this|the\s+following)\s+url|"
    r"authentication\s+required|not\s+logged\s+in|sign\s+in\s+(?:to|with)|"
    r"paste\s+(?:the\s+)?authorization\s+code|login\s+required|"
    r"enter\s+(?:your\s+)?api\s+key|oauth\s+login|agy\s+login)",
    re.IGNORECASE,
)

_KNOWN_NDJSON_EVENT_TYPES: frozenset[str] = frozenset(
    {
        "text",
        "reasoning",
        "thinking",
        "tool_use",
        "tool_call",
        "tool_result",
        "step_start",
        "step_finish",
        "session_start",
        "session_end",
        "assistant",
        "message",
        "content_block_delta",
        "content_block_start",
        "content_block_stop",
        "result",
        "error",
        "init",
        "system",
    }
)


class AgentAuthRequired(RuntimeError):
    """Raised immediately when a CLI agent prompts for interactive login or lacks credentials."""


class CliStreamEvent(BaseModel):
    """Single streamed stdout/stderr line emitted by `CliAgentRunner`."""

    stream: Literal["stdout", "stderr", "system"]
    line: str


class CliRunResult(BaseModel):
    """Terminal result of running a declarative CLI agent subprocess."""

    agent_name: str
    returncode: int
    stdout: str = ""
    stderr: str = ""
    stdout_lines: list[str] = Field(default_factory=list)
    stderr_lines: list[str] = Field(default_factory=list)
    cancelled: bool = False
    timed_out: bool = False
    duration_ms: float = 0.0
    workspace_dir: str = ""
    command: list[str] = Field(default_factory=list)


def strip_ansi_and_tui(text: str) -> str:
    """Strip ANSI escape codes and box-drawing TUI borders from CLI text."""
    cleaned = _ANSI_CSI_OSC_RE.sub("", text)
    if "\n" not in cleaned and "\r" not in cleaned:
        if _TUI_BOX_LINE_RE.match(cleaned):
            return ""
        stripped = re.sub(r"^\s*[│┃║]\s*", "", cleaned)
        return re.sub(r"\s*[│┃║]\s*$", "", stripped)
    out_lines: list[str] = []
    for raw_ln in cleaned.splitlines():
        if _TUI_BOX_LINE_RE.match(raw_ln):
            continue
        inner = re.sub(r"^\s*[│┃║]\s*", "", raw_ln)
        inner = re.sub(r"\s*[│┃║]\s*$", "", inner)
        if inner.strip():
            out_lines.append(inner.strip())
    return "\n".join(out_lines)


def detect_auth_prompt(text: str) -> str | None:
    """Return stripped prompt text if `text` is an interactive login/auth prompt, else `None`."""
    cleaned = strip_ansi_and_tui(text).strip()
    if not cleaned:
        return None
    if _AUTH_PROMPT_RE.search(cleaned):
        return cleaned
    return None


def _coerce_args_dict(raw_args: Any) -> dict[str, Any]:
    if isinstance(raw_args, Mapping):
        return dict(raw_args)
    if isinstance(raw_args, str) and raw_args.strip():
        try:
            parsed = json.loads(raw_args)
            if isinstance(parsed, dict):
                return parsed
        except json.JSONDecodeError:
            return {"raw": raw_args}
    return {}


def _coerce_result_dict(raw_res: Any) -> dict[str, Any] | None:
    if raw_res is None:
        return None
    if isinstance(raw_res, Mapping):
        return dict(raw_res)
    if isinstance(raw_res, str):
        try:
            parsed = json.loads(raw_res)
            if isinstance(parsed, dict):
                return parsed
        except json.JSONDecodeError:
            pass
        return {"text": raw_res}
    if isinstance(raw_res, list):
        return {"items": list(raw_res)}
    return {"value": raw_res}


def parse_cli_ndjson_line(
    raw_line: str,
    *,
    call_counter: int = 0,
) -> list[dict[str, Any]] | None:
    """Parse one `opencode --format json` or `agy --output-format stream-json` NDJSON line.

    Returns `None` when `raw_line` is plain text or non-event JSON so simple CLI agents
    preserve plain stdout compatibility.
    """
    stripped = strip_ansi_and_tui(raw_line).strip()
    if not stripped or not stripped.startswith("{"):
        return None
    try:
        obj = json.loads(stripped)
    except json.JSONDecodeError:
        return None
    if not isinstance(obj, dict):
        return None

    ev_type = obj.get("type")
    if not isinstance(ev_type, str) or ev_type not in _KNOWN_NDJSON_EVENT_TYPES:
        agy_ev = obj.get("event")
        if not isinstance(agy_ev, str):
            return None
        if agy_ev == "init":
            return [{"kind": "ignore"}]
        if agy_ev == "step_update":
            raw_su = obj.get("step_update")
            if not isinstance(raw_su, Mapping):
                return [{"kind": "ignore"}]
            step_type = str(raw_su.get("step_type") or "")
            state_up = str(raw_su.get("state") or "").upper()
            if step_type == "user_input":
                return [{"kind": "ignore"}]
            su_events: list[dict[str, Any]] = []
            for rkey in ("thinking_delta", "thought_delta"):
                r_val = raw_su.get(rkey)
                if isinstance(r_val, str) and r_val:
                    su_events.append({"kind": "reasoning", "text": r_val})
            t_val = raw_su.get("text_delta")
            if isinstance(t_val, str) and t_val:
                su_events.append({"kind": "text", "delta": t_val})
            raw_tool_name = raw_su.get("tool_name") or raw_su.get("tool")
            if step_type in {
                "tool_call",
                "mcp_tool",
                "call_mcp_tool",
                "tool_execution",
                "command",
            } or isinstance(raw_tool_name, str):
                t_name = str(raw_tool_name or step_type)
                c_id = str(
                    raw_su.get("call_id")
                    or raw_su.get("id")
                    or f"agy_step_{raw_su.get('step_index', call_counter)}"
                )
                if state_up in {"ACTIVE", "RUNNING", "STARTED"}:
                    su_events.append(
                        {
                            "kind": "tool_start",
                            "call_id": c_id,
                            "tool_id": t_name,
                            "arguments": _coerce_args_dict(
                                raw_su.get("input") or raw_su.get("arguments")
                            ),
                        }
                    )
                elif state_up in {"DONE", "COMPLETED", "ERROR", "FAILED"}:
                    is_err = state_up in {"ERROR", "FAILED"}
                    su_events.append(
                        {
                            "kind": "tool_end",
                            "call_id": c_id,
                            "tool_id": t_name,
                            "status": "error" if is_err else "ok",
                            "duration_ms": float(raw_su.get("duration_seconds") or 0.0) * 1000.0,
                            "result": None
                            if is_err
                            else _coerce_result_dict(
                                raw_su.get("output") or raw_su.get("result")
                            ),
                            "error": (
                                str(raw_su["error"])
                                if raw_su.get("error") is not None
                                else None
                            ),
                        }
                    )
            return su_events or [{"kind": "ignore"}]
        if agy_ev == "result":
            raw_res = obj.get("result")
            if not isinstance(raw_res, Mapping):
                return [{"kind": "ignore"}]
            status_up = str(raw_res.get("status") or "").upper()
            is_err = (
                status_up in {"ERROR", "FAILED"}
                or str(raw_res.get("finished_reason") or "").lower() == "error"
                or bool(raw_res.get("error"))
            )
            if is_err:
                err_str = str(
                    raw_res.get("error") or raw_res.get("response") or "CLI agent error"
                )
                if detect_auth_prompt(err_str) or "authentication" in err_str.lower():
                    return [{"kind": "auth_required", "detail": err_str}]
                return [{"kind": "error", "detail": err_str}]
            resp_txt = raw_res.get("response")
            if isinstance(resp_txt, str) and resp_txt:
                return [{"kind": "result_text", "text": resp_txt}]
            return [{"kind": "ignore"}]
        return None

    events: list[dict[str, Any]] = []
    if ev_type in {"step_start", "step_finish", "session_start", "session_end", "init", "system", "content_block_start", "content_block_stop"}:
        return [{"kind": "ignore"}]

    if ev_type == "text":
        raw_part = obj.get("part")
        part: Mapping[str, Any] = raw_part if isinstance(raw_part, Mapping) else obj
        txt = part.get("text") if isinstance(part.get("text"), str) else obj.get("delta")
        if isinstance(txt, str) and txt:
            events.append({"kind": "text", "delta": txt})
        return events or [{"kind": "ignore"}]

    if ev_type in {"reasoning", "thinking"}:
        raw_part = obj.get("part")
        part = raw_part if isinstance(raw_part, Mapping) else obj
        txt = (
            part.get("text")
            if isinstance(part.get("text"), str)
            else part.get("thinking")
            if isinstance(part.get("thinking"), str)
            else obj.get("text")
        )
        if isinstance(txt, str) and txt:
            events.append({"kind": "reasoning", "text": txt})
        return events or [{"kind": "ignore"}]

    if ev_type in {"tool_use", "tool_call"}:
        raw_part = obj.get("part")
        part = raw_part if isinstance(raw_part, Mapping) else obj
        raw_state = part.get("state")
        state: Mapping[str, Any] | None = raw_state if isinstance(raw_state, Mapping) else None
        tool_name = str(
            part.get("tool")
            or part.get("name")
            or obj.get("tool")
            or obj.get("name")
            or "mcp_tool"
        )
        call_id = str(
            part.get("callID")
            or part.get("call_id")
            or part.get("id")
            or obj.get("call_id")
            or obj.get("id")
            or f"cli_call_{call_counter}"
        )
        raw_inp = (
            (state.get("input") if state is not None else None)
            or part.get("input")
            or part.get("arguments")
            or obj.get("input")
            or obj.get("arguments")
        )
        events.append(
            {
                "kind": "tool_start",
                "call_id": call_id,
                "tool_id": tool_name,
                "arguments": _coerce_args_dict(raw_inp),
            }
        )
        if state is not None and str(state.get("status") or "") in {"completed", "error"}:
            is_err = str(state.get("status")) == "error"
            raw_out = state.get("output") if not is_err else None
            raw_err = state.get("error") or (state.get("output") if is_err else None)
            events.append(
                {
                    "kind": "tool_end",
                    "call_id": call_id,
                    "tool_id": tool_name,
                    "status": "error" if is_err else "ok",
                    "duration_ms": float(state.get("duration_ms") or 0.0),
                    "result": _coerce_result_dict(raw_out),
                    "error": str(raw_err) if raw_err is not None else None,
                }
            )
        return events

    if ev_type == "tool_result":
        raw_part = obj.get("part")
        part = raw_part if isinstance(raw_part, Mapping) else obj
        call_id = str(
            part.get("tool_use_id")
            or part.get("callID")
            or part.get("call_id")
            or obj.get("tool_use_id")
            or obj.get("call_id")
            or f"cli_call_{call_counter}"
        )
        tool_name = str(part.get("tool") or part.get("name") or obj.get("name") or "mcp_tool")
        is_err = bool(part.get("is_error") or obj.get("is_error") or part.get("status") == "error")
        content = part.get("output") or part.get("result") or part.get("content") or obj.get("content")
        err_msg = part.get("error") or (str(content) if is_err and content is not None else None)
        events.append(
            {
                "kind": "tool_end",
                "call_id": call_id,
                "tool_id": tool_name,
                "status": "error" if is_err else "ok",
                "duration_ms": float(part.get("duration_ms") or obj.get("duration_ms") or 0.0),
                "result": None if is_err else _coerce_result_dict(content),
                "error": str(err_msg) if err_msg is not None else None,
            }
        )
        return events

    if ev_type == "content_block_delta":
        raw_delta = obj.get("delta")
        delta: Mapping[str, Any] = raw_delta if isinstance(raw_delta, Mapping) else {}
        d_type = str(delta.get("type") or "")
        if d_type == "thinking_delta" or isinstance(delta.get("thinking"), str):
            txt = str(delta.get("thinking") or delta.get("text") or "")
            if txt:
                events.append({"kind": "reasoning", "text": txt})
        else:
            txt = str(delta.get("text") or "")
            if txt:
                events.append({"kind": "text", "delta": txt})
        return events or [{"kind": "ignore"}]

    if ev_type in {"assistant", "message"}:
        raw_msg = obj.get("message")
        msg: Mapping[str, Any] = raw_msg if isinstance(raw_msg, Mapping) else obj
        if ev_type == "message" and str(msg.get("role") or "assistant") != "assistant":
            return [{"kind": "ignore"}]
        content = msg.get("content")
        if isinstance(content, str) and content:
            events.append({"kind": "text", "delta": content})
        elif isinstance(content, list):
            for idx, blk in enumerate(content):
                if not isinstance(blk, Mapping):
                    continue
                btype = str(blk.get("type") or "")
                if btype == "thinking" and isinstance(blk.get("thinking"), str) and blk["thinking"]:
                    events.append({"kind": "reasoning", "text": blk["thinking"]})
                elif btype == "text" and isinstance(blk.get("text"), str) and blk["text"]:
                    events.append({"kind": "text", "delta": blk["text"]})
                elif btype == "tool_use":
                    events.append(
                        {
                            "kind": "tool_start",
                            "call_id": str(blk.get("id") or f"cli_call_{call_counter}_{idx}"),
                            "tool_id": str(blk.get("name") or "mcp_tool"),
                            "arguments": _coerce_args_dict(blk.get("input")),
                        }
                    )
        return events or [{"kind": "ignore"}]

    if ev_type == "result":
        is_err = bool(obj.get("is_error"))
        res_text = obj.get("result") or obj.get("text") or ""
        if is_err:
            err_str = str(res_text or obj.get("error") or "CLI agent error")
            if detect_auth_prompt(err_str):
                return [{"kind": "auth_required", "detail": err_str}]
            return [{"kind": "error", "detail": err_str}]
        if isinstance(res_text, str) and res_text:
            return [{"kind": "result_text", "text": res_text}]
        return [{"kind": "ignore"}]

    if ev_type == "error":
        raw_err = obj.get("error") or obj.get("message") or obj.get("detail") or obj
        if isinstance(raw_err, Mapping):
            err_str = str(raw_err.get("message") or raw_err.get("detail") or json.dumps(raw_err))
        else:
            err_str = str(raw_err)
        if detect_auth_prompt(err_str):
            return [{"kind": "auth_required", "detail": err_str}]
        return [{"kind": "error", "detail": err_str}]

    return None


def _is_within(path: Path, root: Path) -> bool:
    return path == root or root in path.parents


def build_opencode_config_content(
    mcp_url: str | None = None,
    daemon_token: str | None = None,
    *,
    agent_arg: str | None = None,
    allowed_tools: Sequence[str] | None = None,
    stdio_command: Sequence[str] | None = None,
) -> str:
    """Build JSON `OPENCODE_CONFIG_CONTENT` attaching NuklAIn MCP, permissions, and subagent tools."""
    payload: dict[str, Any] = {
        "$schema": "https://opencode.ai/config.json",
        "snapshot": False,
    }

    has_mcp = False
    if stdio_command:
        payload["mcp"] = {
            "nuklain": {
                "type": "local",
                "command": [str(c) for c in stdio_command],
                "enabled": True,
                "timeout": 15000,
            }
        }
        has_mcp = True
    elif mcp_url and mcp_url.strip():
        server_cfg: dict[str, Any] = {
            "type": "remote",
            "url": mcp_url.strip().rstrip("/"),
            "enabled": True,
            "timeout": 15000,
        }
        if daemon_token:
            server_cfg["headers"] = {"Authorization": f"Bearer {daemon_token}"}
        payload["mcp"] = {"nuklain": server_cfg}
        has_mcp = True

    if has_mcp:
        payload["permission"] = {"nuklain*": "allow"}
        clean_arg = agent_arg.strip() if agent_arg else ""
        if clean_arg and not clean_arg.startswith("-") and "/" not in clean_arg and "\\" not in clean_arg:
            tools_map: dict[str, bool] = {"nuklain*": True}
            if allowed_tools:
                for tid in allowed_tools:
                    clean_tid = str(tid).strip()
                    if clean_tid:
                        tools_map[f"nuklain_{clean_tid}"] = True
            payload["agent"] = {
                clean_arg: {
                    "permission": {"nuklain*": "allow"},
                    "tools": tools_map,
                }
            }

    return json.dumps(payload, separators=(",", ":"), sort_keys=True)


def _kill_process_group(proc: asyncio.subprocess.Process) -> None:
    """Kill the entire subprocess session/process group immediately via `SIGKILL`."""
    if proc.returncode is not None:
        return
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except ProcessLookupError:
        return
    except PermissionError:
        with suppress(ProcessLookupError):
            proc.kill()
    except OSError:
        with suppress(ProcessLookupError):
            proc.kill()


class CliAgentRunner:
    """Async subprocess runner for `driver='cli_agent'` using `create_subprocess_exec`."""

    def resolve_target_dir(self, defn: AgentDefinition, workspace_root: Path) -> Path:
        """Resolve and safely contain the agent working directory inside `workspace_root`."""
        ws = workspace_root.resolve()
        m = defn.manifest
        if m.workspace_mode == "active_workspace":
            ws.mkdir(parents=True, exist_ok=True)
            return ws

        raw_sub = Path(m.subfolder)
        if raw_sub.is_absolute() or ".." in raw_sub.parts:
            raise PermissionError(
                f"Agent subfolder must stay relative inside workspace_root, got {m.subfolder!r}."
            )
        target = (ws / raw_sub).resolve()
        if not _is_within(target, ws):
            raise PermissionError(
                f"Agent subfolder {m.subfolder!r} escapes workspace_root via symlink."
            )
        target.mkdir(parents=True, exist_ok=True)
        return target

    def resolve_wrapper_path(
        self,
        wrapper: str,
        *,
        workspace_root: Path,
        defn_path: Path | None = None,
    ) -> Path:
        """Resolve a `bwrap_wrapper` path against workspace or repository root."""
        raw = Path(wrapper)
        if raw.is_absolute():
            if raw.is_file():
                return raw
            raise FileNotFoundError(f"Configured bwrap_wrapper not found: {raw}")

        candidates = [(workspace_root.resolve() / raw).resolve()]
        repo_root = find_repo_root(workspace_root) or find_repo_root(defn_path) or find_repo_root()
        if repo_root is not None:
            candidates.append((repo_root / raw).resolve())
        data_root = get_bundled_data_root()
        if data_root is not None:
            candidates.append((data_root / raw).resolve())

        for cand in candidates:
            if cand.is_file():
                return cand
        raise FileNotFoundError(f"Configured bwrap_wrapper `{wrapper}` not found in workspace or repository.")

    def build_env(
        self,
        defn: AgentDefinition,
        *,
        workspace_root: Path,
        target_dir: Path,
        daemon_url: str | None = None,
        mcp_url: str | None = None,
        daemon_token: str | None = None,
        env_overrides: Mapping[str, str] | None = None,
    ) -> dict[str, str]:
        """Build sanitized subprocess environment including NuklAIn MCP config when enabled."""
        env = dict(os.environ)
        for stale_key in (
            "NUKLAIN_DAEMON_URL",
            "NUKLAIN_MCP_URL",
            "NUKLAIN_DAEMON_TOKEN",
            "OPENCODE_CONFIG_CONTENT",
        ):
            env.pop(stale_key, None)

        m = defn.manifest
        env["NUKLAIN_AGENT_NAME"] = m.name
        env["NUKLAIN_AGENT_DRIVER"] = m.driver
        env["NUKLAIN_AGENT_BINARY"] = m.binary or ""
        env["NUKLAIN_AGENT_ARG"] = m.agent_arg or ""
        env["NUKLAIN_WORKSPACE_ROOT"] = str(workspace_root.resolve())
        env["NUKLAIN_TARGET_DIR"] = str(target_dir.resolve())
        env["NUKLAIN_WORKSPACE_MODE"] = m.workspace_mode
        env["NUKLAIN_MEMORY_MAX"] = m.memory_max
        env["NUKLAIN_CPU_QUOTA"] = m.cpu_quota
        env["NUKLAIN_TIMEOUT_S"] = str(m.timeout_s)
        env.setdefault("NUKLAIN_THINKING_MODE", os.environ.get("NUKLAIN_THINKING_MODE", "auto"))
        if m.tools:
            env["NUKLAIN_AGENT_TOOLS"] = ",".join(m.tools)
        if m.api_key_env:
            env["NUKLAIN_API_KEY_ENV"] = m.api_key_env
        env["NUKLAIN_ALLOW_DBUS_KEYRING"] = "1" if m.allow_dbus_keyring else "0"
        if m.stdio_only:
            env["NUKLAIN_MCP_STDIO"] = "1"

        stdio_cmd: list[str] | None = None
        if m.attach_mcp and m.stdio_only:
            nkl_exe = resolve_cli_binary("nkl")
            stdio_cmd = (
                [nkl_exe, "mcp", "--attach-ui", "--workspace", str(workspace_root.resolve())]
                if nkl_exe
                else [
                    sys.executable,
                    "-m",
                    "nuklain.cli",
                    "mcp",
                    "--attach-ui",
                    "--workspace",
                    str(workspace_root.resolve()),
                ]
            )

        if m.attach_mcp and stdio_cmd is not None:
            env["OPENCODE_CONFIG_CONTENT"] = build_opencode_config_content(
                agent_arg=m.agent_arg,
                allowed_tools=m.tools,
                stdio_command=stdio_cmd,
            )
        elif m.attach_mcp and daemon_url and daemon_url.strip():
            clean_daemon = daemon_url.strip().rstrip("/")
            resolved_mcp = (mcp_url.strip() if mcp_url and mcp_url.strip() else f"{clean_daemon}/mcp").rstrip("/")
            env["NUKLAIN_DAEMON_URL"] = clean_daemon
            env["NUKLAIN_MCP_URL"] = resolved_mcp
            if daemon_token:
                env["NUKLAIN_DAEMON_TOKEN"] = daemon_token
            env["OPENCODE_CONFIG_CONTENT"] = build_opencode_config_content(
                resolved_mcp,
                daemon_token=daemon_token,
                agent_arg=m.agent_arg,
                allowed_tools=m.tools,
            )
        elif (m.binary or "").strip().endswith("opencode"):
            env["OPENCODE_CONFIG_CONTENT"] = build_opencode_config_content(
                agent_arg=m.agent_arg,
                allowed_tools=m.tools,
            )

        if env_overrides:
            for key, val in env_overrides.items():
                env[str(key)] = str(val)

        return env

    def build_command(
        self,
        defn: AgentDefinition,
        prompt: str,
        *,
        workspace_root: Path,
        target_dir: Path,
    ) -> list[str]:
        """Build argument vector (never invoking a shell) for `bwrap` or `direct` execution."""
        m = defn.manifest
        if m.driver != "cli_agent":
            raise ValueError(f"CliAgentRunner requires driver='cli_agent', got {m.driver!r}.")

        if m.sandbox == "bwrap":
            if not m.bwrap_wrapper:
                raise ValueError(f"Agent `{m.name}` uses sandbox='bwrap' without `bwrap_wrapper`.")
            wrapper_path = self.resolve_wrapper_path(
                m.bwrap_wrapper,
                workspace_root=workspace_root,
                defn_path=defn.path,
            )
            cmd = [str(wrapper_path), str(target_dir)]
            if prompt:
                cmd.append(prompt)
            return cmd

        if not m.binary:
            raise ValueError(f"Agent `{m.name}` uses sandbox='direct' without `binary`.")
        binary_tok = m.binary.strip()
        resolved_bin = resolve_cli_binary(binary_tok)
        if not resolved_bin:
            raise FileNotFoundError(f"CLI agent binary not found on PATH: {binary_tok!r}")
        cmd = [resolved_bin]
        if m.agent_arg and m.agent_arg.strip():
            cmd.extend(shlex.split(m.agent_arg))
        if prompt:
            cmd.append(prompt)
        return cmd

    async def stream(
        self,
        defn: AgentDefinition,
        prompt: str,
        *,
        workspace_root: Path | None = None,
        daemon_url: str | None = None,
        mcp_url: str | None = None,
        daemon_token: str | None = None,
        cancel_event: asyncio.Event | None = None,
        timeout_s: float | None = None,
        env_overrides: Mapping[str, str] | None = None,
    ) -> AsyncIterator[CliStreamEvent | CliRunResult]:
        """Spawn the CLI agent with `start_new_session=True`, stream lines, and yield `CliRunResult`."""
        ws = (workspace_root or Path(".")).resolve()
        target_dir = self.resolve_target_dir(defn, ws)
        cmd = self.build_command(defn, prompt, workspace_root=ws, target_dir=target_dir)
        env = self.build_env(
            defn,
            workspace_root=ws,
            target_dir=target_dir,
            daemon_url=daemon_url,
            mcp_url=mcp_url,
            daemon_token=daemon_token,
            env_overrides=env_overrides,
        )
        effective_timeout = float(timeout_s if timeout_s is not None else defn.manifest.timeout_s)
        t0 = time.perf_counter()

        if cancel_event is not None and cancel_event.is_set():
            yield CliRunResult(
                agent_name=defn.manifest.name,
                returncode=-signal.SIGKILL,
                cancelled=True,
                duration_ms=0.0,
                workspace_dir=str(target_dir),
                command=cmd,
            )
            return

        proc = await asyncio.create_subprocess_exec(
            *cmd,
            stdin=asyncio.subprocess.DEVNULL,
            stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.PIPE,
            cwd=str(target_dir),
            env=env,
            start_new_session=True,
        )

        stdout_lines: list[str] = []
        stderr_lines: list[str] = []
        queue: asyncio.Queue[tuple[Literal["stdout", "stderr"], str] | None] = asyncio.Queue()

        async def _pump(
            stream_obj: asyncio.StreamReader | None,
            stream_name: Literal["stdout", "stderr"],
        ) -> None:
            if stream_obj is None:
                return
            buf = ""
            try:
                while True:
                    try:
                        if buf:
                            raw = await asyncio.wait_for(stream_obj.read(4096), timeout=0.15)
                        else:
                            raw = await stream_obj.read(4096)
                    except TimeoutError:
                        if buf and detect_auth_prompt(buf) is not None:
                            await queue.put((stream_name, buf))
                            buf = ""
                        continue

                    if not raw:
                        if buf:
                            await queue.put((stream_name, buf))
                            buf = ""
                        break
                    buf += raw.decode("utf-8", errors="replace")
                    while "\n" in buf:
                        line, buf = buf.split("\n", 1)
                        await queue.put((stream_name, line.rstrip("\r")))
                    if buf and detect_auth_prompt(buf) is not None:
                        await queue.put((stream_name, buf.rstrip("\r")))
                        buf = ""
            except asyncio.CancelledError:
                return

        async def _pump_both() -> None:
            try:
                await asyncio.gather(
                    _pump(proc.stdout, "stdout"),
                    _pump(proc.stderr, "stderr"),
                )
            finally:
                await queue.put(None)

        pump_task = asyncio.create_task(_pump_both())
        cancel_task = (
            asyncio.create_task(cancel_event.wait())
            if cancel_event is not None
            else None
        )

        cancelled = False
        timed_out = False
        auth_exc: AgentAuthRequired | None = None
        deadline = time.monotonic() + effective_timeout

        try:
            while True:
                if cancel_event is not None and cancel_event.is_set():
                    cancelled = True
                    _kill_process_group(proc)
                    break

                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    timed_out = True
                    _kill_process_group(proc)
                    break

                get_task: asyncio.Task[tuple[Literal["stdout", "stderr"], str] | None] = asyncio.create_task(
                    queue.get()
                )
                wait_set: set[asyncio.Task[Any]] = {get_task}
                if cancel_task is not None and not cancel_task.done():
                    wait_set.add(cancel_task)

                done_tasks, _pending = await asyncio.wait(
                    wait_set,
                    timeout=remaining,
                    return_when=asyncio.FIRST_COMPLETED,
                )

                if not done_tasks:
                    get_task.cancel()
                    with suppress(asyncio.CancelledError):
                        await get_task
                    timed_out = True
                    _kill_process_group(proc)
                    break

                if cancel_task is not None and cancel_task in done_tasks:
                    get_task.cancel()
                    with suppress(asyncio.CancelledError):
                        await get_task
                    cancelled = True
                    _kill_process_group(proc)
                    break

                item = await get_task
                if item is None:
                    break
                stream_name, line = item

                # Fast-fail if CLI agent emits an interactive auth/login prompt
                parsed_ndjson = parse_cli_ndjson_line(line) if stream_name == "stdout" else None
                if parsed_ndjson is not None:
                    auth_ev = next((e for e in parsed_ndjson if e.get("kind") == "auth_required"), None)
                    if auth_ev is not None:
                        _kill_process_group(proc)
                        auth_exc = AgentAuthRequired(
                            f"Agent `{defn.manifest.name}` requires authentication: {auth_ev['detail']}. "
                            f"Run `nkl agent doctor {defn.manifest.name}` on your host terminal."
                        )
                        break
                else:
                    auth_hit = detect_auth_prompt(line)
                    if auth_hit is not None:
                        _kill_process_group(proc)
                        auth_exc = AgentAuthRequired(
                            f"Agent `{defn.manifest.name}` requires interactive login or API credentials: "
                            f"{auth_hit}. Run `nkl agent doctor {defn.manifest.name}` for setup steps."
                        )
                        break

                if stream_name == "stdout":
                    stdout_lines.append(line)
                else:
                    stderr_lines.append(line)
                yield CliStreamEvent(stream=stream_name, line=line)
        finally:
            if cancelled or timed_out or auth_exc is not None:
                _kill_process_group(proc)
            if cancel_task is not None and not cancel_task.done():
                cancel_task.cancel()
                with suppress(asyncio.CancelledError):
                    await cancel_task
            if not pump_task.done():
                pump_task.cancel()
            with suppress(asyncio.CancelledError):
                await pump_task
            await proc.wait()

        if auth_exc is not None:
            raise auth_exc

        elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 3)
        rc = proc.returncode if proc.returncode is not None else -signal.SIGKILL
        yield CliRunResult(
            agent_name=defn.manifest.name,
            returncode=rc,
            stdout="\n".join(stdout_lines),
            stderr="\n".join(stderr_lines),
            stdout_lines=stdout_lines,
            stderr_lines=stderr_lines,
            cancelled=cancelled,
            timed_out=timed_out,
            duration_ms=elapsed_ms,
            workspace_dir=str(target_dir),
            command=cmd,
        )

    async def run(
        self,
        defn: AgentDefinition,
        prompt: str,
        *,
        workspace_root: Path | None = None,
        daemon_url: str | None = None,
        mcp_url: str | None = None,
        daemon_token: str | None = None,
        cancel_event: asyncio.Event | None = None,
        timeout_s: float | None = None,
        env_overrides: Mapping[str, str] | None = None,
        on_event: Callable[[CliStreamEvent], Any] | None = None,
    ) -> CliRunResult:
        """Run the CLI agent to completion (or cancel/timeout) and return `CliRunResult`."""
        final_result: CliRunResult | None = None
        async for item in self.stream(
            defn,
            prompt,
            workspace_root=workspace_root,
            daemon_url=daemon_url,
            mcp_url=mcp_url,
            daemon_token=daemon_token,
            cancel_event=cancel_event,
            timeout_s=timeout_s,
            env_overrides=env_overrides,
        ):
            if isinstance(item, CliStreamEvent):
                if on_event is not None:
                    maybe_coro = on_event(item)
                    if asyncio.iscoroutine(maybe_coro):
                        await maybe_coro
            else:
                final_result = item
        if final_result is None:
            raise RuntimeError(f"CliAgentRunner failed to produce a result for `{defn.manifest.name}`.")
        return final_result
