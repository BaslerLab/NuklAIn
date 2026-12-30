"""Pure-stdlib YAML frontmatter Markdown parser and declarative agent registry.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import nuklain.identity as _identity
from nuklain.agents.schema import (
    AgentDefinition,
    AgentManifest,
    AgentStatusSummary,
    agent_status_summary,
)
from nuklain.resources import resolve_bundled_plugins_dir, resolve_config_dir

_INT_RE = re.compile(r"^[+-]?[0-9]+$")
_FLOAT_RE = re.compile(r"^[+-]?(?:[0-9]+\.[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")


class AgentNotFoundError(KeyError):
    """Raised when a requested declarative agent name is not registered."""


class AgentFrontmatterError(ValueError):
    """Raised when a declarative agent `.md` file has invalid YAML frontmatter."""


def _strip_inline_comment(raw: str) -> str:
    in_single = False
    in_double = False
    escaped = False
    for idx, ch in enumerate(raw):
        if escaped:
            escaped = False
            continue
        if ch == "\\" and in_double:
            escaped = True
            continue
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif ch == "#" and not in_single and not in_double:
            if idx == 0 or raw[idx - 1].isspace():
                return raw[:idx].rstrip()
    return raw.rstrip()


def _split_inline_list(inner: str) -> list[str]:
    items: list[str] = []
    buf: list[str] = []
    in_single = False
    in_double = False
    escaped = False
    for ch in inner:
        if escaped:
            buf.append(ch)
            escaped = False
            continue
        if ch == "\\" and in_double:
            buf.append(ch)
            escaped = True
            continue
        if ch == "'" and not in_double:
            in_single = not in_single
            buf.append(ch)
        elif ch == '"' and not in_single:
            in_double = not in_double
            buf.append(ch)
        elif ch == "," and not in_single and not in_double:
            token = "".join(buf).strip()
            if token:
                items.append(token)
            buf.clear()
        else:
            buf.append(ch)
    tail = "".join(buf).strip()
    if tail:
        items.append(tail)
    return items


def _parse_yaml_scalar(raw: str) -> Any:
    text = _strip_inline_comment(raw.strip())
    if not text:
        return None
    if text.startswith("[") and text.endswith("]"):
        inner = text[1:-1].strip()
        if not inner:
            return []
        return [_parse_yaml_scalar(item) for item in _split_inline_list(inner)]
    if len(text) >= 2 and text[0] == '"' and text[-1] == '"':
        inner = text[1:-1]
        return (
            inner.replace('\\"', '"')
            .replace("\\n", "\n")
            .replace("\\t", "\t")
            .replace("\\\\", "\\")
        )
    if len(text) >= 2 and text[0] == "'" and text[-1] == "'":
        return text[1:-1].replace("''", "'")

    low = text.lower()
    if low in {"null", "~"}:
        return None
    if low == "true":
        return True
    if low == "false":
        return False
    if _INT_RE.match(text):
        return int(text)
    if _FLOAT_RE.match(text):
        return float(text)
    return text


def _parse_yaml_block(lines: list[str], start_idx: int = 0, base_indent: int = 0) -> tuple[Any, int]:
    """Parse a deterministic YAML mapping or sequence block using pure stdlib."""
    n = len(lines)
    idx = start_idx
    while idx < n and (not lines[idx].strip() or lines[idx].lstrip().startswith("#")):
        idx += 1
    if idx >= n:
        return {}, idx

    first_stripped = lines[idx].lstrip()
    first_indent = len(lines[idx]) - len(first_stripped)
    if first_indent < base_indent:
        return {}, idx

    if first_stripped.startswith("- ") or first_stripped == "-":
        seq_out: list[Any] = []
        while idx < n:
            line = lines[idx]
            if not line.strip() or line.lstrip().startswith("#"):
                idx += 1
                continue
            cur_indent = len(line) - len(line.lstrip())
            if cur_indent < first_indent:
                break
            stripped = line.lstrip()
            if not (stripped.startswith("- ") or stripped == "-"):
                break
            val_part = stripped[2:].strip() if len(stripped) > 1 else ""
            seq_out.append(_parse_yaml_scalar(val_part))
            idx += 1
        return seq_out, idx

    mapping: dict[str, Any] = {}
    while idx < n:
        line = lines[idx]
        if not line.strip() or line.lstrip().startswith("#"):
            idx += 1
            continue
        cur_indent = len(line) - len(line.lstrip())
        if cur_indent < first_indent:
            break
        stripped = line.strip()
        if ":" not in stripped:
            raise AgentFrontmatterError(f"Invalid YAML frontmatter line: {line!r}")
        key_raw, val_raw = stripped.split(":", 1)
        key = str(_parse_yaml_scalar(key_raw.strip()) or key_raw.strip())
        val_clean = _strip_inline_comment(val_raw.strip())

        if val_clean.startswith("[") and not val_clean.endswith("]"):
            # Multiline inline list
            buf = [val_clean]
            idx += 1
            while idx < n and not _strip_inline_comment(lines[idx].strip()).endswith("]"):
                buf.append(_strip_inline_comment(lines[idx].strip()))
                idx += 1
            if idx < n:
                buf.append(_strip_inline_comment(lines[idx].strip()))
                idx += 1
            mapping[key] = _parse_yaml_scalar(" ".join(buf))
            continue

        if not val_clean:
            nxt = idx + 1
            while nxt < n and (not lines[nxt].strip() or lines[nxt].lstrip().startswith("#")):
                nxt += 1
            if nxt < n and (len(lines[nxt]) - len(lines[nxt].lstrip())) > cur_indent:
                nested, idx = _parse_yaml_block(lines, nxt, cur_indent + 1)
                mapping[key] = nested
            else:
                mapping[key] = None
                idx += 1
        else:
            mapping[key] = _parse_yaml_scalar(val_clean)
            idx += 1

    return mapping, idx


def parse_agent_markdown(text: str, *, path: Path | None = None) -> AgentDefinition:
    """Parse YAML frontmatter + Markdown instructions into an `AgentDefinition`."""
    cleaned = text.lstrip("\ufeff")
    lines = cleaned.splitlines()
    start_idx = 0
    while start_idx < len(lines) and not lines[start_idx].strip():
        start_idx += 1

    if start_idx >= len(lines) or lines[start_idx].strip() != "---":
        raise AgentFrontmatterError(
            f"Agent markdown{f' ({path})' if path else ''} must start with YAML frontmatter `---`."
        )

    end_idx: int | None = None
    for idx in range(start_idx + 1, len(lines)):
        if lines[idx].strip() in {"---", "..."}:
            end_idx = idx
            break
    if end_idx is None:
        raise AgentFrontmatterError(
            f"Unterminated YAML frontmatter block{f' in {path}' if path else ''}."
        )

    fm_lines = lines[start_idx + 1 : end_idx]
    body_lines = lines[end_idx + 1 :]
    parsed_raw, _ = _parse_yaml_block(fm_lines, 0, 0)
    if not isinstance(parsed_raw, dict):
        raise AgentFrontmatterError("Agent frontmatter must decode to a YAML mapping.")

    data = dict(parsed_raw)
    if "name" in data and not data.get("title"):
        data["title"] = str(data["name"])
    data.setdefault("description", "")

    manifest = AgentManifest.model_validate(data)
    instructions = "\n".join(body_lines).strip()
    return AgentDefinition(manifest=manifest, instructions_markdown=instructions, path=path)


def load_agent_definition(path: Path) -> AgentDefinition:
    """Load and validate an `AgentDefinition` from a `.md` file."""
    resolved = path.resolve()
    return parse_agent_markdown(resolved.read_text(encoding="utf-8"), path=resolved)


class AgentRegistry:
    """Registry of declarative `.md` agents across `configs/agents/`, `plugins/agents/`, and `.nuklain/agents/`."""

    def __init__(self) -> None:
        self._agents: dict[str, AgentDefinition] = {}
        self.discovery_errors: dict[Path, str] = {}

    def register(self, defn: AgentDefinition) -> None:
        """Register or override an `AgentDefinition` by `manifest.name`."""
        self._agents[defn.manifest.name] = defn

    def has(self, name: str) -> bool:
        """Return True if an agent with `name` is registered."""
        return name in self._agents

    def get(self, name: str) -> AgentDefinition:
        """Return `AgentDefinition` for `name` or raise `AgentNotFoundError`."""
        defn = self._agents.get(name)
        if defn is None:
            raise AgentNotFoundError(f"Unknown agent: `{name}`")
        return defn

    def list_names(self) -> list[str]:
        """Return registered agent names sorted deterministically."""
        return sorted(self._agents)

    def list_agents(self) -> list[AgentDefinition]:
        """Return all registered `AgentDefinition` objects sorted by name."""
        return [self._agents[name] for name in self.list_names()]

    def list_statuses(self, *, workspace_root: Path | None = None) -> list[AgentStatusSummary]:
        """Return safe status summaries for all registered agents."""
        return [agent_status_summary(defn, workspace_root=workspace_root) for defn in self.list_agents()]

    @classmethod
    def discover(
        cls,
        *,
        workspace_root: Path | None = None,
        repo_root: Path | None = None,
        agent_dirs: Sequence[Path] | None = None,
        strict: bool = False,
    ) -> AgentRegistry:
        """Scan `configs/agents/`, `plugins/agents/`, and `.nuklain/agents/` for `.md` manifests."""
        registry = cls()
        search_dirs: list[Path] = []
        seen_dirs: set[Path] = set()

        def _add_dir(candidate: Path) -> None:
            resolved = candidate.resolve()
            if resolved.is_dir() and resolved not in seen_dirs:
                seen_dirs.add(resolved)
                search_dirs.append(resolved)

        if agent_dirs is not None:
            for d in agent_dirs:
                _add_dir(d)
        else:
            ws_res = workspace_root.resolve() if workspace_root is not None else None
            repo_res = (
                repo_root.resolve()
                if repo_root is not None
                else (_identity.find_repo_root(ws_res) or _identity.find_repo_root())
            )
            bases: list[Path] = []
            if repo_res is not None:
                bases.append(repo_res)
            if ws_res is not None and ws_res not in bases:
                bases.append(ws_res)
            for base in bases:
                for rel in ("configs/agents", "plugins/agents", ".nuklain/agents"):
                    _add_dir(base / rel)
            if repo_res is None:
                cfg_agents = resolve_config_dir("configs/agents", env_var=None)
                if cfg_agents is not None:
                    _add_dir(cfg_agents)
                bundled_plugins = resolve_bundled_plugins_dir()
                if bundled_plugins is not None:
                    _add_dir(bundled_plugins / "agents")

        for directory in search_dirs:
            for md_file in sorted(directory.glob("*.md")):
                if md_file.name.startswith(".") or md_file.name.lower() == "readme.md":
                    continue
                try:
                    defn = load_agent_definition(md_file)
                    registry.register(defn)
                except Exception as exc:
                    if strict:
                        raise
                    registry.discovery_errors[md_file.resolve()] = str(exc)

        return registry


def get_default_agent_registry(
    *,
    workspace_root: Path | None = None,
    repo_root: Path | None = None,
) -> AgentRegistry:
    """Discover and return the `AgentRegistry` for the workspace and repository."""
    return AgentRegistry.discover(workspace_root=workspace_root, repo_root=repo_root)
