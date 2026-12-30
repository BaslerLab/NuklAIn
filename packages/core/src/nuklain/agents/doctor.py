"""Agent readiness diagnostics (`nkl agent doctor` & `/api/agents/{name}/doctor`).

Verifies external CLI binaries, credential availability (API keys, keyring,
`.opencode-secrets`, OAuth files, D-Bus keyring visibility), `bwrap` wrapper
dry-run execution, and live `/mcp` Streamable HTTP handshakes without ever
printing secret values or invoking interactive login prompts.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import os
import shutil
import subprocess
from collections.abc import Awaitable, Callable
from pathlib import Path
from typing import Any

import httpx
from pydantic import BaseModel, Field

from nuklain.agents.registry import AgentRegistry
from nuklain.agents.schema import (
    AgentDefinition,
    _check_api_key_present,
    _resolve_wrapper_file,
    has_agy_credentials,
    resolve_cli_binary,
)

McpProbeCallback = Callable[[], dict[str, Any] | Awaitable[dict[str, Any]]]


class AgentDoctorCheck(BaseModel):
    """Single diagnostic step inside an `AgentDoctorReport`."""

    name: str
    ok: bool
    detail: str = ""


class AgentDoctorReport(BaseModel):
    """Structured readiness and remediation report for one configured agent."""

    agent: str
    name: str
    driver: str
    sandbox: str
    ready: bool
    binary_found: bool
    binary_path: str | None = None
    credentials_ok: bool
    credentials_detail: str = ""
    auth_ok: bool
    bwrap_ok: bool
    wrapper_path: str | None = None
    mcp_ok: bool
    mcp_detail: str = ""
    daemon_connected: bool = False
    checks: list[AgentDoctorCheck] = Field(default_factory=list)
    issues: list[str] = Field(default_factory=list)
    remediation: list[str] = Field(default_factory=list)
    login_commands: list[str] = Field(default_factory=list)
    remediation_commands: list[str] = Field(default_factory=list)
    detail: str = ""


def _describe_credentials(
    defn: AgentDefinition,
    *,
    workspace_root: Path | None,
) -> tuple[bool, str, bool]:
    """Return `(credentials_ok, safe_detail, is_agy_like)` without leaking secrets."""
    m = defn.manifest
    binary_name = (m.binary or "").strip()
    is_agy = m.driver == "cli_agent" and (
        binary_name.endswith("agy") or m.name.startswith("agy")
    )

    if is_agy:
        ok, cred_detail = has_agy_credentials()
        dbus_addr = os.environ.get("DBUS_SESSION_BUS_ADDRESS", "").strip()
        uid = os.getuid() if hasattr(os, "getuid") else 0
        user_bus = Path(f"/run/user/{uid}/bus")
        user_keyring = Path(f"/run/user/{uid}/keyring")
        dbus_notes: list[str] = [
            "sandbox hostname='sandbox'",
            f"dbus_keyring={'on' if m.allow_dbus_keyring else 'off'}",
        ]
        if dbus_addr:
            dbus_notes.append("DBUS_SESSION_BUS_ADDRESS set on host")
        if user_bus.exists():
            dbus_notes.append(f"{user_bus} present")
        if user_keyring.exists():
            dbus_notes.append(f"{user_keyring} present")
        suffix = f" ({'; '.join(dbus_notes)})" if dbus_notes else ""
        if ok:
            detail_msg = (
                f"{cred_detail}{suffix} — if sandbox OAuth fails, re-run "
                "`~/.local/bin/agy-bwrap antigravity-pro .nuklain/agent_work 'Reply OK'` or `agy`."
            )
            return True, detail_msg, True
        return False, f"{cred_detail}{suffix}", True

    if m.driver == "cli_agent":
        env_var = m.api_key_env.strip() if m.api_key_env else ""
        if env_var:
            if os.environ.get(env_var, "").strip():
                return True, f"Environment variable `{env_var}` is set.", False
            ok = _check_api_key_present(m, workspace_root=workspace_root)
            if ok:
                if env_var == "LLM_PLATFORM_API_KEY":
                    return (
                        True,
                        "Credential resolved via keyring or `~/.opencode-secrets` / `~/.bashrc`.",
                        False,
                    )
                return True, f"Credential `{env_var}` resolved via OS keyring.", False
            return (
                False,
                f"Missing `{env_var}` in environment, OS keyring, or `~/.opencode-secrets`.",
                False,
            )
        return True, "No API key environment variable required by agent manifest.", False

    # openai_compat agent
    env_var = m.api_key_env.strip() if m.api_key_env else ""
    if env_var and os.environ.get(env_var, "").strip():
        return True, f"Environment variable `{env_var}` is set.", False
    try:
        from nuklain.agent.fred import load_llm_profile, resolve_api_key

        prof = load_llm_profile(m.profile, workspace_root=workspace_root)
        resolved = resolve_api_key(prof, allow_local_placeholder=True)
        if resolved is not None:
            return (
                True,
                f"Profile `{prof.name}` (`{prof.base_url}`) resolved credentials.",
                False,
            )
        return (
            False,
            f"Profile `{prof.name}` requires `{prof.api_key_env}` (env or keyring).",
            False,
        )
    except Exception as exc:
        return False, f"Could not inspect LLM profile `{m.profile}`: {exc}", False


def _run_bwrap_dry_run_check(
    defn: AgentDefinition,
    *,
    workspace_root: Path | None,
    binary_path: str | None,
) -> tuple[bool, str | None, str]:
    """Verify wrapper script and `bwrap` execution via `NUKLAIN_BWRAP_DRY_RUN=1`."""
    m = defn.manifest
    if m.driver != "cli_agent":
        return True, None, "Built-in OpenAI-compatible driver does not require bwrap."
    if m.sandbox != "bwrap":
        return True, None, f"Sandbox mode is `{m.sandbox}` (no bwrap required)."

    wrapper = _resolve_wrapper_file(
        m.bwrap_wrapper,
        workspace_root=workspace_root,
        defn_path=defn.path,
    )
    if wrapper is None:
        return False, None, f"bwrap wrapper `{m.bwrap_wrapper}` not found."
    if not os.access(wrapper, os.X_OK):
        return False, str(wrapper), f"bwrap wrapper `{wrapper}` is not executable."

    bwrap_bin = shutil.which("bwrap")
    if bwrap_bin is None:
        return False, str(wrapper), "`bwrap` binary not found in PATH."

    ws = (workspace_root or Path.cwd()).resolve()
    from nuklain.agents.runner import CliAgentRunner

    runner = CliAgentRunner()
    target_dir = runner.resolve_target_dir(defn, ws)
    env = runner.build_env(
        defn,
        workspace_root=ws,
        target_dir=target_dir,
        env_overrides={
            "NUKLAIN_BWRAP_DRY_RUN": "1",
            "NUKLAIN_AGENT_BINARY": binary_path or (m.binary or m.name),
        },
    )

    try:
        proc = subprocess.run(
            ["bash", str(wrapper), str(target_dir), "doctor check"],
            env=env,
            capture_output=True,
            text=True,
            timeout=5.0,
            check=False,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return False, str(wrapper), f"Dry-run failed for `{wrapper.name}`: {exc}"

    if proc.returncode != 0:
        err_snip = (proc.stderr or proc.stdout or "").strip().splitlines()
        msg = err_snip[-1] if err_snip else f"exit code {proc.returncode}"
        return False, str(wrapper), f"Dry-run returned non-zero ({proc.returncode}): {msg}"

    return True, str(wrapper), f"Wrapper `{wrapper.name}` dry-run passed (`{bwrap_bin}`)."


async def _probe_live_mcp(
    *,
    daemon_url: str | None,
    token: str | None,
    workspace_root: Path | None,
    mcp_probe: McpProbeCallback | None,
) -> tuple[bool, bool, str]:
    """Return `(mcp_ok, daemon_connected, detail)` via internal callback or HTTP `/mcp`."""
    if mcp_probe is not None:
        try:
            raw = mcp_probe()
            res = await raw if asyncio.iscoroutine(raw) or hasattr(raw, "__await__") else raw
            if isinstance(res, dict):
                ok = bool(res.get("ok", True))
                session_id = str(res.get("session_id") or "")
                detail = str(res.get("detail") or "")
                if not detail:
                    detail = (
                        f"Internal `/mcp` initialize succeeded (session `{session_id}`)."
                        if ok and session_id
                        else "Internal `/mcp` initialize succeeded."
                        if ok
                        else "Internal `/mcp` probe returned failure."
                    )
                return ok, True, detail
        except Exception as exc:
            return False, True, f"Internal `/mcp` probe raised `{exc}`."

    resolved_url = daemon_url.strip().rstrip("/") if daemon_url and daemon_url.strip() else None
    resolved_token = token
    if resolved_url is None and workspace_root is not None:
        from nuklain.mcp.server import discover_daemon_connection

        conn = discover_daemon_connection(workspace_root)
        if conn is not None:
            resolved_url, discovered_tok = conn
            if resolved_token is None:
                resolved_token = discovered_tok

    if resolved_url is None:
        return (
            False,
            False,
            "No running NuklAIn daemon discovered in workspace; start `nkl app` or `nkl daemon` for live `/mcp` tools.",
        )

    headers: dict[str, str] = {
        "Content-Type": "application/json",
        "Accept": "application/json, text/event-stream",
    }
    if resolved_token:
        headers["Authorization"] = f"Bearer {resolved_token}"

    payload = {
        "jsonrpc": "2.0",
        "id": "doctor-mcp-probe",
        "method": "initialize",
        "params": {
            "protocolVersion": "2025-03-26",
            "capabilities": {},
            "clientInfo": {"name": "nuklain-doctor", "version": "1.0.0"},
        },
    }
    mcp_url = f"{resolved_url.rstrip('/')}/mcp"
    try:
        async with httpx.AsyncClient(timeout=3.5) as client:
            resp = await client.post(mcp_url, json=payload, headers=headers)
            sess_hdr = resp.headers.get("Mcp-Session-Id") or resp.headers.get("mcp-session-id")
            if resp.status_code != 200:
                return False, True, f"POST {mcp_url} returned HTTP {resp.status_code}."
            body = resp.json()
            if "error" in body and body["error"]:
                return False, True, f"POST {mcp_url} returned JSON-RPC error: {body['error']}"
            if not sess_hdr:
                return False, True, f"POST {mcp_url} succeeded but omitted `Mcp-Session-Id` header."
            return True, True, f"Live `/mcp` initialize succeeded at `{mcp_url}` (session `{sess_hdr}`)."
    except Exception as exc:
        return False, True, f"Failed reaching `{mcp_url}`: {exc}"


def _build_remediation(
    defn: AgentDefinition,
    *,
    is_agy: bool,
    binary_found: bool,
    credentials_ok: bool,
    bwrap_ok: bool,
    mcp_ok: bool,
    daemon_connected: bool,
) -> tuple[list[str], list[str], list[str]]:
    """Build `(remediation_notes, login_commands, issues)` for UI modal & CLI output."""
    m = defn.manifest
    notes: list[str] = []
    cmds: list[str] = []
    issues: list[str] = []

    if not binary_found:
        issues.append(f"CLI binary `{m.binary or m.name}` was not found in PATH or standard user bin dirs.")
        if is_agy:
            notes.append("Install Antigravity CLI (`agy`) or place it on PATH / `~/.local/bin/agy`.")
            cmds.append("which agy || ls -la ~/.local/bin/agy")
        else:
            notes.append(f"Install `{m.binary or m.name}` and verify it is executable on PATH.")
            cmds.append(f"which {m.binary or m.name}")

    if not credentials_ok:
        if is_agy:
            issues.append("No active `agy` OAuth session or `GEMINI_API_KEY` detected.")
            notes.append(
                "Interactive browser/OAuth login cannot run inside headless `bwrap`; authenticate on your host terminal first, or export `GEMINI_API_KEY`."
            )
            cmds.extend(
                [
                    "agy auth login",
                    "export GEMINI_API_KEY=\"<your-gemini-api-key>\"",
                    "nkl doctor --set-key gemini",
                ]
            )
        elif (m.api_key_env or "") == "LLM_PLATFORM_API_KEY" or m.name.startswith("opencode"):
            issues.append("Missing `LLM_PLATFORM_API_KEY` in environment, OS keyring, or `~/.opencode-secrets`.")
            notes.append(
                "Store your sciCORE/OpenCode API key in `~/.opencode-secrets` or your OS keyring (`nkl doctor --set-key`)."
            )
            cmds.extend(
                [
                    "echo 'export LLM_PLATFORM_API_KEY=\"<your-key>\"' >> ~/.opencode-secrets && chmod 600 ~/.opencode-secrets",
                    f"nkl doctor --set-key {m.name}",
                ]
            )
        else:
            env_key = m.api_key_env or m.profile or m.name
            issues.append(f"Missing credential `{env_key}` for agent `{m.name}`.")
            notes.append(f"Export `{env_key}` in your shell or save it to NuklAIn's keyring.")
            cmds.append(f"export {env_key}=\"<your-api-key>\"")

    if not bwrap_ok:
        issues.append("`bwrap` isolation wrapper or bubblewrap binary check failed.")
        notes.append("Ensure `bubblewrap` (`bwrap`) is installed (`apt install bubblewrap`) and the wrapper script is executable.")
        if m.bwrap_wrapper:
            cmds.append(f"chmod +x {m.bwrap_wrapper}")

    if m.driver == "cli_agent" and m.attach_mcp and not mcp_ok:
        if daemon_connected:
            issues.append("Daemon `/mcp` Streamable HTTP handshake failed.")
            notes.append("Verify NuklAIn daemon health and bearer token authentication on `/mcp`.")
            cmds.append(f"nkl agent doctor {m.name} --json")
        else:
            notes.append("Start the NuklAIn daemon (`nkl app` or `nkl daemon`) so CLI agents attach live `/mcp` workbench tools.")
            cmds.append("nkl daemon --workspace .")

    return notes, cmds, issues


async def diagnose_agent(
    name: str,
    *,
    workspace_root: Path | None = None,
    daemon_url: str | None = None,
    token: str | None = None,
    mcp_probe: McpProbeCallback | None = None,
    registry: AgentRegistry | None = None,
) -> AgentDoctorReport:
    """Run all 4 readiness checks for a single named agent."""
    ws = workspace_root.resolve() if workspace_root is not None else None
    reg = registry or AgentRegistry.discover(workspace_root=ws)
    defn = reg.get(name)
    m = defn.manifest

    if m.driver == "cli_agent":
        binary_path = resolve_cli_binary(m.binary)
        binary_found = binary_path is not None
        binary_detail = (
            f"Resolved `{m.binary}` -> `{binary_path}`."
            if binary_found
            else f"Binary `{m.binary or m.name}` not found on PATH or standard user dirs."
        )
    else:
        binary_path = None
        binary_found = True
        binary_detail = f"Uses in-process `{m.driver}` driver (profile `{m.profile or 'default'}`)."

    credentials_ok, credentials_detail, is_agy = _describe_credentials(
        defn,
        workspace_root=ws,
    )
    bwrap_ok, wrapper_path, bwrap_detail = _run_bwrap_dry_run_check(
        defn,
        workspace_root=ws,
        binary_path=binary_path,
    )

    if m.driver == "cli_agent" and m.attach_mcp:
        mcp_ok, daemon_connected, mcp_detail = await _probe_live_mcp(
            daemon_url=daemon_url,
            token=token,
            workspace_root=ws,
            mcp_probe=mcp_probe,
        )
    elif m.driver == "cli_agent":
        mcp_ok = True
        daemon_connected = False
        mcp_detail = "Agent manifest sets `attach_mcp: false`."
    else:
        mcp_ok = True
        daemon_connected = mcp_probe is not None or daemon_url is not None
        mcp_detail = "In-process Fred agent mounts NuklAIn tools directly."

    notes, cmds, issues = _build_remediation(
        defn,
        is_agy=is_agy,
        binary_found=binary_found,
        credentials_ok=credentials_ok,
        bwrap_ok=bwrap_ok,
        mcp_ok=mcp_ok,
        daemon_connected=daemon_connected,
    )

    mcp_required = bool(m.driver == "cli_agent" and m.attach_mcp and daemon_connected)
    ready = bool(
        binary_found
        and credentials_ok
        and bwrap_ok
        and (mcp_ok or not mcp_required)
    )

    checks = [
        AgentDoctorCheck(name="binary", ok=binary_found, detail=binary_detail),
        AgentDoctorCheck(name="credentials", ok=credentials_ok, detail=credentials_detail),
        AgentDoctorCheck(name="bwrap", ok=bwrap_ok, detail=bwrap_detail),
        AgentDoctorCheck(name="mcp", ok=mcp_ok, detail=mcp_detail),
    ]
    summary_detail = (
        f"Agent `{m.name}` is ready."
        if ready
        else "; ".join(issues)
        if issues
        else f"Agent `{m.name}` has unresolved readiness issues."
    )

    return AgentDoctorReport(
        agent=m.name,
        name=m.name,
        driver=m.driver,
        sandbox=m.sandbox,
        ready=ready,
        binary_found=binary_found,
        binary_path=binary_path,
        credentials_ok=credentials_ok,
        credentials_detail=credentials_detail,
        auth_ok=credentials_ok,
        bwrap_ok=bwrap_ok,
        wrapper_path=wrapper_path,
        mcp_ok=mcp_ok,
        mcp_detail=mcp_detail,
        daemon_connected=daemon_connected,
        checks=checks,
        issues=issues,
        remediation=notes,
        login_commands=cmds,
        remediation_commands=cmds,
        detail=summary_detail,
    )


async def diagnose_all_agents(
    *,
    workspace_root: Path | None = None,
    daemon_url: str | None = None,
    token: str | None = None,
    mcp_probe: McpProbeCallback | None = None,
) -> list[AgentDoctorReport]:
    """Run doctor diagnostics for every registered agent in discovery order."""
    ws = workspace_root.resolve() if workspace_root is not None else None
    reg = AgentRegistry.discover(workspace_root=ws)
    reports: list[AgentDoctorReport] = []
    for defn in reg.list_agents():
        reports.append(
            await diagnose_agent(
                defn.manifest.name,
                workspace_root=ws,
                daemon_url=daemon_url,
                token=token,
                mcp_probe=mcp_probe,
                registry=reg,
            )
        )
    return reports


def diagnose_agent_sync(
    name: str,
    *,
    workspace_root: Path | None = None,
    daemon_url: str | None = None,
    token: str | None = None,
) -> AgentDoctorReport:
    """Synchronous convenience wrapper around `diagnose_agent`."""
    return asyncio.run(
        diagnose_agent(
            name,
            workspace_root=workspace_root,
            daemon_url=daemon_url,
            token=token,
        )
    )


def format_doctor_summary_lines(report: AgentDoctorReport) -> list[str]:
    """Format a compact plain-text diagnostic summary suitable for CLI or JSON fallback."""
    lines = [
        f"Agent: {report.name} (driver={report.driver}, sandbox={report.sandbox}) -> "
        + ("READY" if report.ready else "NOT READY")
    ]
    for chk in report.checks:
        icon = "OK" if chk.ok else "FAIL"
        lines.append(f"  [{icon}] {chk.name}: {chk.detail}")
    if report.remediation:
        lines.append("  Remediation:")
        for item in report.remediation:
            lines.append(f"    - {item}")
    if report.login_commands:
        lines.append("  Commands:")
        for cmd in report.login_commands:
            lines.append(f"    $ {cmd}")
    return lines


def inspect_open_host_mcp_path() -> str | None:
    """Return host `~/.gemini/config/mcp_config.json` path string when present."""
    cand = Path.home() / ".gemini" / "config" / "mcp_config.json"
    return str(cand) if cand.is_file() else None


def load_safe_host_mcp_preview() -> list[str]:
    """Return server names configured in host `~/.gemini/config/mcp_config.json` if readable."""
    cand = Path.home() / ".gemini" / "config" / "mcp_config.json"
    if not cand.is_file():
        return []
    try:
        raw = json.loads(cand.read_text(encoding="utf-8"))
        servers = raw.get("mcpServers")
        if isinstance(servers, dict):
            return sorted(str(k) for k in servers.keys())
    except (OSError, ValueError):
        pass
    return []
