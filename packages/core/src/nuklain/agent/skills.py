"""Progressive-disclosure Fred skill playbook registry (`configs/skills/*/SKILL.md`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

import nuklain.identity as _identity
from nuklain.resources import resolve_config_dir


class SkillNotFoundError(KeyError):
    """Raised when a requested Fred skill ID is not registered."""


class SkillFrontmatterError(ValueError):
    """Raised when a `SKILL.md` file has invalid or missing YAML frontmatter."""


class SkillSpec(BaseModel):
    """Loaded modular Fred playbook loaded on demand via `load_skill`."""

    skill_id: str
    name: str
    description: str
    triggers: list[str] = Field(default_factory=list)
    body: str
    path: Path | None = None


def _strip_quotes(raw: str) -> str:
    val = raw.strip()
    if len(val) >= 2 and val[0] == val[-1] and val[0] in {'"', "'"}:
        return val[1:-1]
    return val


def _parse_frontmatter(lines: list[str]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    i = 0
    n = len(lines)
    while i < n:
        raw_line = lines[i]
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            i += 1
            continue
        if ":" not in stripped:
            raise SkillFrontmatterError(f"Invalid YAML frontmatter line in SKILL.md: {raw_line!r}")
        key, val_raw = stripped.split(":", 1)
        key = _strip_quotes(key)
        val = val_raw.strip()
        if val.startswith("[") and val.endswith("]"):
            inner = val[1:-1].strip()
            out[key] = [_strip_quotes(tok) for tok in inner.split(",") if tok.strip()] if inner else []
            i += 1
            continue
        if not val:
            items: list[str] = []
            j = i + 1
            while j < n:
                nxt = lines[j].strip()
                if not nxt or nxt.startswith("#"):
                    j += 1
                    continue
                if nxt.startswith("- "):
                    items.append(_strip_quotes(nxt[2:]))
                    j += 1
                    continue
                break
            out[key] = items
            i = j
            continue
        out[key] = _strip_quotes(val)
        i += 1
    return out


def parse_skill_markdown(
    text: str,
    *,
    skill_id: str | None = None,
    path: Path | None = None,
) -> SkillSpec:
    """Parse a `SKILL.md` file with YAML frontmatter and Markdown instructions."""
    lines = text.lstrip("\ufeff").splitlines()
    start = 0
    while start < len(lines) and not lines[start].strip():
        start += 1
    if start >= len(lines) or lines[start].strip() != "---":
        raise SkillFrontmatterError(
            f"Skill markdown{f' ({path})' if path else ''} must start with YAML frontmatter `---`."
        )
    end: int | None = None
    for idx in range(start + 1, len(lines)):
        if lines[idx].strip() in {"---", "..."}:
            end = idx
            break
    if end is None:
        raise SkillFrontmatterError(
            f"Unterminated YAML frontmatter block{f' in {path}' if path else ''}."
        )

    meta = _parse_frontmatter(lines[start + 1 : end])
    resolved_id = (
        skill_id
        or (path.parent.name if path is not None else None)
        or str(meta.get("name") or "").strip()
    )
    if not resolved_id:
        raise SkillFrontmatterError("Skill must define `name` or reside in `<skill_id>/SKILL.md`.")
    name = str(meta.get("name") or resolved_id).strip()
    description = str(meta.get("description") or "").strip()
    if not description:
        raise SkillFrontmatterError(f"Skill `{resolved_id}` requires a non-empty `description`.")

    raw_triggers = meta.get("triggers")
    triggers: list[str] = (
        [str(t).strip() for t in raw_triggers if str(t).strip()]
        if isinstance(raw_triggers, list)
        else []
    )
    body = "\n".join(lines[end + 1 :]).strip()
    return SkillSpec(
        skill_id=resolved_id,
        name=name,
        description=description,
        triggers=triggers,
        body=body,
        path=path,
    )


class SkillRegistry:
    """Registry of modular Fred skills discovered from `configs/skills/` and `.nuklain/skills/`."""

    def __init__(self) -> None:
        self._skills: dict[str, SkillSpec] = {}
        self.discovery_errors: dict[Path, str] = {}

    def register(self, spec: SkillSpec) -> None:
        """Register or override a `SkillSpec` by `skill_id`."""
        self._skills[spec.skill_id] = spec

    def has(self, skill_id: str) -> bool:
        """Return True if `skill_id` (or matching `name`) is registered."""
        return self._resolve_key(skill_id) is not None

    def _resolve_key(self, skill_id: str) -> str | None:
        key = skill_id.strip()
        if not key:
            return None
        if key in self._skills:
            return key
        low = key.lower()
        for sid, spec in self._skills.items():
            if sid.lower() == low or spec.name.lower() == low:
                return sid
        return None

    def get(self, skill_id: str) -> SkillSpec:
        """Return `SkillSpec` for `skill_id` or raise `SkillNotFoundError`."""
        resolved = self._resolve_key(skill_id)
        if resolved is None:
            available = ", ".join(self.list_ids()) or "(none)"
            raise SkillNotFoundError(
                f"Unknown skill `{skill_id}`. Available skills: {available}."
            )
        return self._skills[resolved]

    def list_ids(self) -> list[str]:
        """Return sorted skill IDs."""
        return sorted(self._skills)

    def list_skills(self) -> list[SkillSpec]:
        """Return all registered `SkillSpec` objects sorted by `skill_id`."""
        return [self._skills[k] for k in self.list_ids()]

    def render_compact_index(self) -> str:
        """Render a compact `(skill_id, 1-line description)` index for Fred's system prompt."""
        skills = self.list_skills()
        if not skills:
            return ""
        lines = [
            "## Skills Index (call `load_skill(skill_id)` before specialized workflows)",
            *[f"- `{s.skill_id}`: {s.description}" for s in skills],
        ]
        return "\n".join(lines)

    def match_intent_hints(self, user_prompt: str, *, max_hints: int = 2) -> list[str]:
        """Return up to `max_hints` skill IDs whose triggers or IDs match `user_prompt`."""
        low = user_prompt.lower()
        tokens = set(re.findall(r"[a-z0-9_]+", low))
        scored: list[tuple[int, str]] = []
        for spec in self.list_skills():
            hits = 0
            for trig in spec.triggers:
                t_low = trig.lower()
                if " " in t_low or "-" in t_low:
                    if t_low in low:
                        hits += 2
                elif t_low in tokens:
                    hits += 1
            if spec.skill_id.lower() in low:
                hits += 2
            if hits > 0:
                scored.append((hits, spec.skill_id))
        scored.sort(key=lambda item: (-item[0], item[1]))
        return [sid for _, sid in scored[:max_hints]]

    @classmethod
    def discover(
        cls,
        *,
        workspace_root: Path | None = None,
        repo_root: Path | None = None,
        skill_dirs: Sequence[Path] | None = None,
        strict: bool = False,
    ) -> SkillRegistry:
        """Discover `SKILL.md` playbooks in `configs/skills/` and `<workspace>/.nuklain/skills/`."""
        registry = cls()
        search_dirs: list[Path] = []
        seen_dirs: set[Path] = set()

        def _add_dir(candidate: Path) -> None:
            resolved = candidate.resolve()
            if resolved.is_dir() and resolved not in seen_dirs:
                seen_dirs.add(resolved)
                search_dirs.append(resolved)

        if skill_dirs is not None:
            for d in skill_dirs:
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
                for rel in ("configs/skills", ".nuklain/skills"):
                    _add_dir(base / rel)
            if repo_res is None:
                cfg_skills = resolve_config_dir("configs/skills", env_var=None)
                if cfg_skills is not None:
                    _add_dir(cfg_skills)

        for directory in search_dirs:
            for skill_folder in sorted(directory.iterdir()):
                if not skill_folder.is_dir() or skill_folder.name.startswith("."):
                    continue
                md_file = skill_folder / "SKILL.md"
                if not md_file.is_file():
                    continue
                try:
                    spec = parse_skill_markdown(
                        md_file.read_text(encoding="utf-8"),
                        skill_id=skill_folder.name,
                        path=md_file.resolve(),
                    )
                    registry.register(spec)
                except Exception as exc:
                    if strict:
                        raise
                    registry.discovery_errors[md_file.resolve()] = str(exc)

        return registry


__all__ = [
    "SkillFrontmatterError",
    "SkillNotFoundError",
    "SkillRegistry",
    "SkillSpec",
    "parse_skill_markdown",
]
