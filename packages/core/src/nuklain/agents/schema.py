"""Pydantic schemas and runtime status helpers for declarative NuklAIn agents.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import re
import shutil
from pathlib import Path
from typing import Any, Literal

import keyring
from pydantic import BaseModel, Field, field_validator

from nuklain.agent.fred import load_llm_profile, resolve_api_key
from nuklain.identity import find_repo_root
from nuklain.resources import get_bundled_data_root


class AgentManifest(BaseModel):
    """Declarative metadata parsed from YAML frontmatter of an agent `.md` definition."""

    name: str
    title: str
    description: str
    driver: Literal["openai_compat", "cli_agent"]
    sandbox: Literal["bwrap", "direct"] = "bwrap"
    profile: str | None = None
    api_key_env: str | None = None
    binary: str | None = None
    bwrap_wrapper: str | None = None
    agent_arg: str | None = None
    attach_mcp: bool = True
    allow_dbus_keyring: bool = False
    stdio_only: bool = False
    workspace_mode: Literal["active_workspace", "subfolder"] = "subfolder"
    subfolder: str = ".nuklain/agent_work"
    timeout_s: float = Field(default=180.0, gt=0.0)
    memory_max: str = "4G"
    cpu_quota: str = "400%"
    tools: list[str] = Field(default_factory=list)

    @field_validator("name")
    @classmethod
    def _validate_name(cls, value: str) -> str:
        clean = value.strip()
        if not clean:
            raise ValueError("Agent `name` must not be empty.")
        return clean

    @field_validator("tools", mode="before")
    @classmethod
    def _coerce_tools(cls, value: Any) -> list[str]:
        if value is None:
            return []
        if isinstance(value, str):
            return [part.strip() for part in value.split(",") if part.strip()]
        if isinstance(value, list):
            return [str(item).strip() for item in value if str(item).strip()]
        raise ValueError("`tools` must be a list of strings.")


class AgentDefinition(BaseModel):
    """Loaded declarative agent pairing `AgentManifest` with its Markdown instructions and source path."""

    manifest: AgentManifest
    instructions_markdown: str = ""
    path: Path | None = None


class AgentStatusSummary(dict[str, Any]):
    """Dictionary- and attribute-accessible runtime availability summary (never exposes keys)."""

    @property
    def name(self) -> str:
        return str(self["name"])

    @property
    def driver(self) -> str:
        return str(self["driver"])

    @property
    def sandbox(self) -> str:
        return str(self["sandbox"])

    @property
    def api_key_present(self) -> bool:
        return bool(self["api_key_present"])

    @property
    def binary_available(self) -> bool:
        return bool(self["binary_available"])

    @property
    def wrapper_available(self) -> bool:
        return bool(self["wrapper_available"])

    @property
    def ready(self) -> bool:
        return bool(self["ready"])

    def model_dump(self, **_kwargs: Any) -> dict[str, Any]:
        """Return a plain dict copy suitable for JSON serialization."""
        return dict(self)


def resolve_cli_binary(binary: str | None) -> str | None:
    """Resolve an agent CLI executable from explicit path, PATH, or standard user bin dirs."""
    if not binary or not binary.strip():
        return None
    token = binary.strip()
    if "/" in token or "\\" in token:
        cand = Path(token)
        return str(cand) if cand.is_file() and os.access(cand, os.X_OK) else None
    found = shutil.which(token)
    if found:
        return found
    home = Path.home()
    for rel_dir in (".local/bin", ".opencode/bin", ".pixi/bin", "bin"):
        cand = home / rel_dir / token
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
    return None


def _check_binary_available(binary: str | None) -> bool:
    return resolve_cli_binary(binary) is not None


def _resolve_wrapper_file(
    wrapper: str | None,
    *,
    workspace_root: Path | None = None,
    defn_path: Path | None = None,
) -> Path | None:
    if not wrapper or not wrapper.strip():
        return None
    raw = Path(wrapper.strip())
    if raw.is_absolute():
        return raw if raw.is_file() else None
    candidates: list[Path] = []
    if workspace_root is not None:
        candidates.append((workspace_root / raw).resolve())
    repo_root = find_repo_root(workspace_root) or find_repo_root(defn_path) or find_repo_root()
    if repo_root is not None:
        candidates.append((repo_root / raw).resolve())
    data_root = get_bundled_data_root()
    if data_root is not None:
        candidates.append((data_root / raw).resolve())
    for cand in candidates:
        if cand.is_file():
            return cand
    return None


def has_agy_credentials() -> tuple[bool, str]:
    """Check whether Antigravity CLI (`agy`) has an API key or local OAuth credentials."""
    for env_key in ("GEMINI_API_KEY", "GOOGLE_API_KEY"):
        if os.environ.get(env_key, "").strip():
            return True, f"Environment variable `{env_key}` is set."
    for account in ("gemini", "agy", "agy-flash", "agy-pro", "GEMINI_API_KEY"):
        try:
            kr_val = keyring.get_password("nuklain", account)
        except Exception:
            kr_val = None
        if kr_val and kr_val.strip():
            return True, f"OS keyring credential `{account}` found."

    home = Path.home()
    oauth_candidates = (
        home / ".gemini" / "jetski-standalone-oauth-token",
        home / ".gemini" / "antigravity-cli" / "antigravity-oauth-token",
        home / ".gemini" / "oauth_creds.json",
    )
    for cand in oauth_candidates:
        try:
            if cand.is_file() and cand.stat().st_size > 0:
                return True, f"OAuth token file found at `{cand.name}`."
        except OSError:
            continue
    return False, "Missing `agy` OAuth login or `GEMINI_API_KEY`."


def _check_api_key_present(
    manifest: AgentManifest,
    *,
    workspace_root: Path | None = None,
) -> bool:
    env_var = manifest.api_key_env.strip() if manifest.api_key_env else ""
    if env_var:
        if os.environ.get(env_var, "").strip():
            return True
        if manifest.driver == "openai_compat" and manifest.profile:
            try:
                prof = load_llm_profile(manifest.profile, workspace_root=workspace_root)
                if resolve_api_key(prof, allow_local_placeholder=False):
                    return True
            except Exception:
                pass
        for account in tuple(k for k in (manifest.profile, manifest.name, env_var) if k):
            try:
                kr_val = keyring.get_password("nuklain", account)
            except Exception:
                kr_val = None
            if kr_val and kr_val.strip():
                return True
        if env_var == "LLM_PLATFORM_API_KEY":
            key_pat = re.compile(
                r"""^\s*(?:export\s+)?LLM_PLATFORM_API_KEY=['"]?([^\s'"#]+)['"]?\s*(?:#.*)?$"""
            )
            home = Path.home()
            for candidate in (home / ".opencode-secrets", home / ".bashrc"):
                try:
                    if candidate.is_file():
                        for line in candidate.read_text(encoding="utf-8", errors="ignore").splitlines():
                            m_key = key_pat.match(line)
                            if m_key and m_key.group(1).strip():
                                return True
                except OSError:
                    continue
        return False

    if manifest.driver == "cli_agent" and (
        (manifest.binary or "").strip().endswith("agy") or manifest.name.startswith("agy")
    ):
        ok, _ = has_agy_credentials()
        return ok

    if manifest.driver == "openai_compat":
        try:
            prof = load_llm_profile(manifest.profile, workspace_root=workspace_root)
            return resolve_api_key(prof, allow_local_placeholder=True) is not None
        except Exception:
            return True

    return True


def agent_status_summary(
    defn: AgentDefinition,
    *,
    workspace_root: Path | None = None,
) -> AgentStatusSummary:
    """Compute safe runtime status (`api_key_present`, `binary_available`, etc.) without exposing secrets."""
    m = defn.manifest
    api_key_present = _check_api_key_present(m, workspace_root=workspace_root)
    binary_available = True if m.driver == "openai_compat" else _check_binary_available(m.binary)
    wrapper_file = _resolve_wrapper_file(
        m.bwrap_wrapper,
        workspace_root=workspace_root,
        defn_path=defn.path,
    )
    wrapper_available = (
        True
        if (m.driver != "cli_agent" or m.sandbox != "bwrap")
        else (wrapper_file is not None and os.access(wrapper_file, os.X_OK))
    )
    ready = api_key_present and binary_available and wrapper_available

    return AgentStatusSummary(
        {
            "name": m.name,
            "title": m.title,
            "description": m.description,
            "driver": m.driver,
            "sandbox": m.sandbox,
            "profile": m.profile,
            "api_key_env": m.api_key_env,
            "api_key_present": api_key_present,
            "binary": m.binary,
            "binary_available": binary_available,
            "wrapper_available": wrapper_available,
            "attach_mcp": m.attach_mcp,
            "workspace_mode": m.workspace_mode,
            "subfolder": m.subfolder,
            "ready": ready,
            "path": str(defn.path) if defn.path is not None else None,
        }
    )
