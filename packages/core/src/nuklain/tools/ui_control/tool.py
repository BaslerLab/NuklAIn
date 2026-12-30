"""Execution handler and ActionSpec registration for `ui_control`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
import importlib
import inspect
import os
import tomllib
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from nuklain.io import load_sequence
from nuklain.registry.loader import load_manifest
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_dir
from nuklain.tools.ui_control.schema import UIControlInput, UIControlOutput, UIControlSettings

_TOOL_DIR = Path(__file__).resolve().parent

_SEQ_EXTENSIONS: tuple[str, ...] = (
    ".nkl",
    ".nkl.gz",
    ".dna",
    ".gb",
    ".gbk",
    ".genbank",
    ".embl",
    ".fasta",
    ".fa",
    ".fna",
    ".ab1",
    ".abi",
    ".scf",
    ".fastq",
    ".fq",
    ".oc.json",
)

_EXT_PRIORITY: dict[str, int] = {
    ".nkl": 0,
    ".nkl.gz": 0,
    ".dna": 1,
    ".gb": 2,
    ".gbk": 2,
    ".genbank": 2,
    ".embl": 2,
    ".fasta": 3,
    ".fa": 3,
    ".fna": 3,
}

_SKIP_WALK_DIRS: frozenset[str] = frozenset(
    {
        ".git",
        ".pixi",
        ".nuklain",
        "node_modules",
        "packages",
        "tests",
        "configs",
        "examples",
        "docs",
        "scripts",
        "plugins",
    }
)


def _matched_seq_extension(filename: str) -> str | None:
    low = filename.lower()
    for ext in _SEQ_EXTENSIONS:
        if low.endswith(ext):
            return ext
    return None


def _strip_seq_extension(name: str) -> str:
    low = name.lower()
    for ext in _SEQ_EXTENSIONS:
        if low.endswith(ext):
            return name[: len(name) - len(ext)]
    return Path(name).stem


def _is_unsafe_target_path(target: str) -> bool:
    if not target or target.startswith(("/", "\\")):
        return True
    norm = target.replace("\\", "/")
    parts = [p for p in norm.split("/") if p and p != "."]
    if not parts:
        return True
    for part in parts:
        low = part.lower()
        if part == ".." or low == "examples" or low.startswith(".git"):
            return True
    return False


def list_workspace_sequence_files(workspace_root: Path, limit: int = 25) -> list[str]:
    """List readable user sequence files under `workspace_root` (depth <= 2, skips internal dirs)."""
    ws = workspace_root.resolve()
    if not ws.is_dir():
        return []
    found: list[str] = []
    for dirpath, dirnames, filenames in os.walk(ws, followlinks=False):
        cur = Path(dirpath)
        rel_dir = cur.relative_to(ws)
        if len(rel_dir.parts) >= 2:
            dirnames[:] = []
        else:
            dirnames[:] = sorted(
                d
                for d in dirnames
                if d.lower() not in _SKIP_WALK_DIRS and not d.lower().endswith("_cache")
            )
        for fname in sorted(filenames):
            if _matched_seq_extension(fname) is None:
                continue
            full = cur / fname
            if not full.is_file():
                continue
            rel = full.relative_to(ws).as_posix()
            if _is_unsafe_target_path(rel):
                continue
            found.append(rel)
            if len(found) >= limit:
                return found
    return found


def _load_record_dict(path: Path) -> dict[str, Any]:
    rec = load_sequence(path)
    if not rec.name:
        rec = rec.model_copy(update={"name": _strip_seq_extension(path.name)})
    return rec.model_dump(mode="json", by_alias=True)


def _normalize_vector_key(val: str) -> str:
    clean = val.strip()
    if _matched_seq_extension(clean) is not None:
        clean = _strip_seq_extension(clean)
    return clean.lower().replace("-", "").replace("_", "").replace(" ", "")


def resolve_and_load_construct_for_ui(
    target: str,
    workspace_root: Path,
) -> tuple[dict[str, Any], str | None] | None:
    """Resolve a workspace sequence file or bundled library vector and load its `SequenceRecord`."""
    clean = target.strip()
    if not clean or clean.lower() == "active":
        return None
    ws = workspace_root.resolve()
    cand_path = Path(clean)
    if cand_path.is_absolute():
        try:
            resolved_abs = cand_path.resolve()
            rel_abs = resolved_abs.relative_to(ws).as_posix()
            if _is_unsafe_target_path(rel_abs):
                return None
            clean = rel_abs
        except ValueError:
            return None
    elif _is_unsafe_target_path(clean):
        return None
    if clean.startswith("./"):
        clean = clean[2:]
    if not clean:
        return None

    candidates: list[Path] = []
    direct = (ws / clean).resolve()
    if direct.is_relative_to(ws) and direct.is_file():
        candidates.append(direct)

    if not candidates:
        for ext in _SEQ_EXTENSIONS:
            cand = (ws / f"{clean}{ext}").resolve()
            if cand.is_relative_to(ws) and cand.is_file():
                candidates.append(cand)
                break

    if candidates:
        chosen = candidates[0]
        rel = chosen.relative_to(ws).as_posix()
        return _load_record_dict(chosen), rel

    # Scan workspace sequence files (depth <= 2) for exact/stem/prefix match
    t_low = clean.lower()
    t_stem = _strip_seq_extension(Path(clean).name).lower()
    ws_files = list_workspace_sequence_files(ws, limit=250)
    scored: list[tuple[int, int, str]] = []
    for rel in ws_files:
        fname = Path(rel).name
        ext = _matched_seq_extension(fname) or ""
        ext_prio = _EXT_PRIORITY.get(ext, 4)
        stem_low = _strip_seq_extension(fname).lower()
        if rel.lower() == t_low or fname.lower() == t_low:
            scored.append((0, ext_prio, rel))
        elif stem_low == t_stem:
            scored.append((1, ext_prio, rel))
        elif len(t_stem) >= 2 and stem_low.startswith(t_stem):
            scored.append((2, ext_prio, rel))

    if scored:
        scored.sort()
        chosen = (ws / scored[0][2]).resolve()
        if chosen.is_relative_to(ws) and chosen.is_file():
            return _load_record_dict(chosen), scored[0][2]

    # Fallback: bundled library vectors under configs/vectors/
    vector_dirs: list[Path] = []
    ws_vec = (ws / "configs" / "vectors").resolve()
    if ws_vec.is_dir():
        vector_dirs.append(ws_vec)
    resolved_vec = resolve_config_dir("configs/vectors", workspace_root=ws)
    if resolved_vec is not None and resolved_vec.resolve() not in vector_dirs:
        vector_dirs.append(resolved_vec.resolve())
    default_vec = resolve_config_dir("configs/vectors", env_var=None)
    if default_vec is not None and default_vec.resolve() not in vector_dirs:
        vector_dirs.append(default_vec.resolve())

    norm_q = _normalize_vector_key(clean)
    for vec_dir in vector_dirs:
        idx_path = vec_dir / "vectors_index.toml"
        if not idx_path.is_file():
            continue
        try:
            idx_data = tomllib.loads(idx_path.read_text(encoding="utf-8"))
        except Exception:
            continue
        vectors = idx_data.get("vectors")
        if not isinstance(vectors, list):
            continue
        for entry in vectors:
            if not isinstance(entry, dict):
                continue
            keys: list[str] = []
            for kfield in ("id", "name", "file"):
                if isinstance(entry.get(kfield), str):
                    keys.append(str(entry[kfield]))
            raw_aliases = entry.get("aliases")
            if isinstance(raw_aliases, list):
                keys.extend(str(a) for a in raw_aliases if isinstance(a, str))
            if any(
                k.lower() in {t_low, t_stem} or _normalize_vector_key(k) == norm_q
                for k in keys
            ):
                rel_file = str(entry.get("file") or "").strip()
                if rel_file:
                    vec_file = (vec_dir / rel_file).resolve()
                    if vec_file.is_relative_to(vec_dir.resolve()) and vec_file.is_file():
                        return _load_record_dict(vec_file), None

    return None


def _to_plain_dict(obj: Any) -> dict[str, Any]:
    """Convert a Pydantic model or mapping into a JSON-compatible plain dictionary."""
    if obj is None:
        return {}
    if hasattr(obj, "model_dump"):
        dumped = obj.model_dump(mode="json")
        return dict(dumped) if isinstance(dumped, Mapping) else {}
    if isinstance(obj, Mapping):
        return copy.deepcopy(dict(obj))
    return {}


def _deep_merge(base: dict[str, Any], updates: Mapping[str, Any]) -> dict[str, Any]:
    """Recursively merge `updates` onto `base` without mutating either mapping."""
    merged = copy.deepcopy(base)
    for key, value in updates.items():
        existing = merged.get(key)
        if isinstance(existing, dict) and isinstance(value, Mapping):
            merged[key] = _deep_merge(existing, value)
        else:
            merged[key] = copy.deepcopy(value)
    return merged


def _resolve_config_dir(workspace_root: Path) -> Path | None:
    """Resolve the UI TOML directory from `NUKLAIN_CONFIG_DIR` or workspace configs."""
    env_dir = os.environ.get("NUKLAIN_CONFIG_DIR", "").strip()
    if env_dir:
        return Path(env_dir).resolve()
    for candidate in (workspace_root / "configs", workspace_root):
        if any(
            (candidate / fname).is_file()
            for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml")
        ):
            return candidate
    if (workspace_root / "configs").is_dir():
        return workspace_root / "configs"
    return None


def _invoke_ui_helper(
    fn: Any,
    workspace_root: Path,
    *positional: Any,
    extra_kw: dict[str, Any] | None = None,
) -> Any:
    """Invoke a `nuklain.ui_config` helper across both `config_dir` and legacy signatures."""
    sig = inspect.signature(fn)
    params = sig.parameters
    kwargs: dict[str, Any] = {}
    if "config_dir" in params:
        kwargs["config_dir"] = _resolve_config_dir(workspace_root)
    else:
        for ws_key in ("workspace_root", "repo_root", "root"):
            if ws_key in params:
                kwargs[ws_key] = workspace_root
                break
    for k, v in (extra_kw or {}).items():
        if k in params and k not in kwargs:
            kwargs[k] = v
    return fn(*positional, **kwargs)


def _instantiate_journal(workspace_root: Path) -> Any | None:
    """Best-effort instantiation of `ChangeJournal(workspace_root)` when available."""
    try:
        journal_mod = importlib.import_module("nuklain.journal")
    except ImportError:
        return None
    cls = getattr(journal_mod, "ChangeJournal", None)
    if cls is None:
        return None
    try:
        return cls(workspace_root)
    except Exception:
        return None


def _load_ui_settings(workspace_root: Path) -> tuple[dict[str, Any] | None, str | None]:
    """Lazily load plain-text UI TOML settings via `nuklain.ui_config`."""
    try:
        mod = importlib.import_module("nuklain.ui_config")
    except ImportError:
        return None, "`nuklain.ui_config` module is not available yet; returning empty settings fallback."

    loader = getattr(mod, "load_ui_config", None)
    if loader is None:
        return None, "`nuklain.ui_config.load_ui_config` is not defined."

    loaded = _invoke_ui_helper(loader, workspace_root)
    return _to_plain_dict(loaded), None


def _update_ui_settings(
    workspace_root: Path,
    patch: dict[str, Any],
    *,
    persist: bool,
) -> tuple[dict[str, Any] | None, dict[str, Any] | None, str | None, bool]:
    """Lazily validate and apply a settings patch via `nuklain.ui_config`.

    Returns ``(updated_dict, before_dict, warning, journal_handled)``.
    """
    try:
        mod = importlib.import_module("nuklain.ui_config")
    except ImportError:
        return (
            copy.deepcopy(patch),
            None,
            "`nuklain.ui_config` is not available yet; returning unpersisted patch preview.",
            False,
        )

    before_settings, _ = _load_ui_settings(workspace_root)
    updater = getattr(mod, "update_ui_config", None)
    bundle_cls = getattr(mod, "UiConfigBundle", None)

    if not persist:
        updater_params = inspect.signature(updater).parameters if updater is not None else {}
        if "persist" not in updater_params and bundle_cls is not None and before_settings is not None:
            base = dict(before_settings)
            base.pop("version", None)
            merged = _deep_merge(base, patch)
            validated = bundle_cls.model_validate(merged)
            return _to_plain_dict(validated), before_settings, None, True

    if updater is None:
        return (
            copy.deepcopy(patch),
            before_settings,
            "`nuklain.ui_config.update_ui_config` is not defined.",
            False,
        )

    sig = inspect.signature(updater)
    params = sig.parameters
    kwargs: dict[str, Any] = {}
    if "config_dir" in params:
        kwargs["config_dir"] = _resolve_config_dir(workspace_root)
    else:
        for ws_key in ("workspace_root", "repo_root", "root"):
            if ws_key in params:
                kwargs[ws_key] = workspace_root
                break

    if "persist" in params:
        kwargs["persist"] = persist
    if "actor" in params:
        kwargs["actor"] = "fred"
    if "summary" in params:
        kwargs["summary"] = "Update UI settings via Fred ui_control"

    journal_handled = False
    if persist and "journal" in params:
        journal = _instantiate_journal(workspace_root)
        if journal is not None:
            kwargs["journal"] = journal
            journal_handled = True

    if "patch" in params:
        kwargs["patch"] = patch
        updated = updater(**kwargs)
    elif "settings_patch" in params:
        kwargs["settings_patch"] = patch
        updated = updater(**kwargs)
    else:
        updated = updater(patch, **kwargs)

    updated_dict = _to_plain_dict(updated)
    return updated_dict, before_settings, None, journal_handled


def _record_settings_journal(
    workspace_root: Path,
    patch: dict[str, Any],
    before: dict[str, Any] | None,
    after: dict[str, Any] | None,
) -> None:
    """Best-effort journal notification if `nuklain.journal` exposes a settings helper."""
    journal = _instantiate_journal(workspace_root)
    if journal is None:
        return

    for method_name in ("record_settings_change", "record_ui_settings", "log_ui_settings"):
        fn = getattr(journal, method_name, None)
        if callable(fn):
            try:
                fn(patch=patch, before=before, after=after, actor="fred")
            except Exception:
                pass
            return


def _compact_command(action: str, fields: dict[str, Any]) -> dict[str, Any]:
    cmd: dict[str, Any] = {"action": action}
    for key, value in fields.items():
        if value is not None and value != {} and value != []:
            cmd[key] = copy.deepcopy(value)
    return cmd


def execute(inp: UIControlInput, settings: UIControlSettings, ctx: ActionContext) -> UIControlOutput:
    """Execute a UI control command or UI TOML settings operation."""
    warnings: list[str] = []
    action = inp.action

    if action == "open_pane":
        if not inp.pane:
            raise ValueError("`pane` is required when `action='open_pane'`.")
        cmd = _compact_command(
            action,
            {
                "pane": inp.pane,
                "secondary_pane": inp.secondary_pane,
                "split_enabled": inp.split_enabled,
                "split_ratio": inp.split_ratio,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Requested opening UI pane `{inp.pane}`.",
        )

    if action == "close_pane":
        if not inp.pane:
            raise ValueError("`pane` is required when `action='close_pane'`.")
        cmd = _compact_command(action, {"pane": inp.pane})
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Requested closing UI pane `{inp.pane}`.",
        )

    if action == "split_view":
        if inp.split_ratio is not None and not (0.05 <= inp.split_ratio <= 0.95):
            raise ValueError("`split_ratio` must lie within [0.05, 0.95].")
        cmd = _compact_command(
            action,
            {
                "pane": inp.pane,
                "secondary_pane": inp.secondary_pane,
                "split_enabled": True if inp.split_enabled is None else inp.split_enabled,
                "split_ratio": inp.split_ratio,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary="Updated UI split-view layout configuration.",
        )

    if action in {"open_construct", "open_file"}:
        target = (inp.path or inp.construct_id or "").strip()
        if not target:
            raise ValueError(f"`path` (or `construct_id`) is required when `action='{action}'`.")
        loaded = resolve_and_load_construct_for_ui(target, ctx.workspace_root)
        if loaded is None:
            avail = list_workspace_sequence_files(ctx.workspace_root, limit=10)
            avail_note = ", ".join(avail) if avail else "(none)"
            raise ValueError(
                f"Sequence file or vector `{target}` not found. Available workspace files: {avail_note}."
            )
        rec_dict, rel_path = loaded
        cmd = _compact_command(
            "select_construct",
            {
                "construct_id": rec_dict["id"],
                "path": rel_path,
            },
        )
        label = str(rec_dict.get("name") or rec_dict["id"])
        src_note = rel_path or "vector_library"
        return UIControlOutput(
            status="ok",
            action=action,
            record=rec_dict,
            resolved_path=rel_path,
            ui_command=cmd,
            summary=f"Opened construct `{label}` ({src_note}) in UI.",
        )

    if action == "select_construct":
        if not inp.construct_id:
            raise ValueError("`construct_id` is required when `action='select_construct'`.")
        target = inp.construct_id.strip()
        if target.lower() != "active":
            loaded = resolve_and_load_construct_for_ui(target, ctx.workspace_root)
            if loaded is not None:
                rec_dict, rel_path = loaded
                cmd = _compact_command(
                    action,
                    {
                        "construct_id": rec_dict["id"],
                        "path": rel_path,
                    },
                )
                label = str(rec_dict.get("name") or rec_dict["id"])
                return UIControlOutput(
                    status="ok",
                    action=action,
                    record=rec_dict,
                    resolved_path=rel_path,
                    ui_command=cmd,
                    summary=f"Selected construct `{label}` in UI.",
                )
        cmd = _compact_command(action, {"construct_id": inp.construct_id})
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Selected construct `{inp.construct_id}` in UI.",
        )

    if action == "select_region":
        if inp.start is None or inp.end is None:
            raise ValueError("Both `start` and `end` are required when `action='select_region'`.")
        if inp.start < 0 or inp.end < 0:
            raise ValueError("`start` and `end` must be non-negative 0-based coordinates.")
        cmd = _compact_command(
            action,
            {
                "construct_id": inp.construct_id,
                "start": inp.start,
                "end": inp.end,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Selected region [{inp.start}, {inp.end}) in UI.",
        )

    if action == "select_primers":
        if not inp.fwd_primer and not inp.rev_primer:
            raise ValueError("At least one of `fwd_primer` or `rev_primer` is required for `select_primers`.")
        cmd = _compact_command(
            action,
            {
                "construct_id": inp.construct_id,
                "fwd_primer": inp.fwd_primer,
                "rev_primer": inp.rev_primer,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary="Updated selected primer pair in UI.",
        )

    if action == "open_wizard":
        if not inp.wizard_id:
            raise ValueError("`wizard_id` is required when `action='open_wizard'`.")
        cmd = _compact_command(
            action,
            {
                "wizard_id": inp.wizard_id,
                "construct_id": inp.construct_id,
                "prefill": inp.prefill,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Opened wizard `{inp.wizard_id}` in UI.",
        )

    if action == "open_help":
        topic = inp.help_topic or "overview"
        cmd = _compact_command(action, {"help_topic": topic})
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Opened offline help for `{topic}`.",
        )

    if action == "toggle_layer":
        if not inp.layer:
            raise ValueError("`layer` is required when `action='toggle_layer'`.")
        cmd = _compact_command(action, {"layer": inp.layer, "visible": inp.visible})
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Toggled overlay layer `{inp.layer}`.",
        )

    if action == "get_settings":
        current, warn = _load_ui_settings(ctx.workspace_root)
        if warn:
            warnings.append(warn)
        return UIControlOutput(
            status="warning" if warnings else "ok",
            action=action,
            ui_command=None,
            ui_settings=current,
            summary="Loaded active UI settings." if current is not None else "UI config manager unavailable.",
            warnings=warnings,
        )

    if action == "update_settings":
        patch: dict[str, Any] = copy.deepcopy(inp.settings_patch or {})
        layout_updates: dict[str, Any] = {}
        if inp.split_enabled is not None:
            layout_updates["split_enabled"] = inp.split_enabled
        if inp.split_ratio is not None:
            layout_updates["split_ratio"] = inp.split_ratio
        if inp.fred_dock_width_px is not None:
            layout_updates["fred_dock_width_px"] = inp.fred_dock_width_px
        if inp.fred_dock_position is not None:
            layout_updates["fred_dock_position"] = inp.fred_dock_position
        if layout_updates:
            layout_section = dict(patch.get("layout", {})) if isinstance(patch.get("layout"), Mapping) else {}
            layout_section.update(layout_updates)
            patch["layout"] = layout_section

        if not patch:
            raise ValueError(
                "`settings_patch` or at least one dock/split layout parameter is required for `update_settings`."
            )

        updated, before, warn, journal_handled = _update_ui_settings(
            ctx.workspace_root, patch, persist=settings.persist_settings
        )
        if warn:
            warnings.append(warn)
        elif settings.persist_settings and not journal_handled:
            _record_settings_journal(ctx.workspace_root, patch, before, updated)

        cmd = _compact_command(
            action,
            {
                "settings_patch": patch,
                "ui_settings": updated,
                "fred_dock_width_px": inp.fred_dock_width_px,
                "fred_dock_position": inp.fred_dock_position,
                "split_enabled": inp.split_enabled,
                "split_ratio": inp.split_ratio,
            },
        )
        return UIControlOutput(
            status="warning" if warnings else "ok",
            action=action,
            ui_command=cmd,
            ui_settings=updated,
            summary="Updated UI settings.",
            warnings=warnings,
        )

    if action == "get_state":
        current, warn = _load_ui_settings(ctx.workspace_root)
        if warn:
            warnings.append(warn)
        cmd = _compact_command(
            action,
            {
                "pane": inp.pane,
                "construct_id": inp.construct_id,
            },
        )
        return UIControlOutput(
            status="warning" if warnings else "ok",
            action=action,
            ui_command=cmd,
            ui_settings=current,
            summary="Collected UI state and settings snapshot.",
            warnings=warnings,
        )

    if action == "fetch_and_open":
        if not inp.provider or not inp.provider.strip():
            raise ValueError("`provider` is required when `action='fetch_and_open'`.")
        if not inp.accession or not inp.accession.strip():
            raise ValueError("`accession` is required when `action='fetch_and_open'`.")
        cmd = _compact_command(
            action,
            {
                "provider": inp.provider.strip(),
                "accession": inp.accession.strip(),
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Requested fetching `{inp.accession.strip()}` from `{inp.provider.strip()}` and opening in UI.",
        )

    if action == "color_features":
        if not inp.color or not inp.color.strip():
            raise ValueError("`color` is required when `action='color_features'`.")
        if not inp.feature_ids and not inp.feature_type:
            raise ValueError(
                "At least one of `feature_ids` or `feature_type` is required when `action='color_features'`."
            )
        cmd = _compact_command(
            action,
            {
                "construct_id": inp.construct_id,
                "feature_ids": inp.feature_ids,
                "feature_type": inp.feature_type,
                "color": inp.color.strip(),
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Requested recoloring features to `{inp.color.strip()}`.",
        )

    if action == "set_panel_visibility":
        if inp.panel is None:
            raise ValueError("`panel` is required when `action='set_panel_visibility'`.")
        if inp.visible is None:
            raise ValueError("`visible` boolean is required when `action='set_panel_visibility'`.")
        cmd = _compact_command(
            action,
            {
                "panel": inp.panel,
                "visible": inp.visible,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Set panel `{inp.panel}` visibility to `{inp.visible}`.",
        )

    if action == "open_bottom_tab":
        if not inp.tab or not inp.tab.strip():
            raise ValueError("`tab` is required when `action='open_bottom_tab'`.")
        cmd = _compact_command(
            action,
            {
                "tab": inp.tab.strip(),
                "split_enabled": inp.split_enabled,
                "secondary_pane": inp.secondary_pane,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Switched bottom view tab to `{inp.tab.strip()}`.",
        )

    if action == "arm_digest":
        if not inp.enzymes:
            raise ValueError("Non-empty `enzymes` list is required when `action='arm_digest'`.")
        cmd = _compact_command(
            action,
            {
                "construct_id": inp.construct_id,
                "enzymes": inp.enzymes,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Armed 2-click restriction digest with {', '.join(inp.enzymes)}.",
        )

    if action == "export_figure":
        if not inp.view or not inp.view.strip():
            raise ValueError("`view` is required when `action='export_figure'`.")
        if inp.format is None:
            raise ValueError("`format` is required when `action='export_figure'`.")
        cmd = _compact_command(
            action,
            {
                "construct_id": inp.construct_id,
                "view": inp.view.strip(),
                "format": inp.format,
                "output_path": inp.output_path,
            },
        )
        return UIControlOutput(
            status="ok",
            action=action,
            ui_command=cmd,
            summary=f"Requested exporting `{inp.view.strip()}` view as `{inp.format}`.",
        )

    # action == "refresh_view"
    cmd = _compact_command(action, {"pane": inp.pane, "construct_id": inp.construct_id})
    return UIControlOutput(
        status="ok",
        action=action,
        ui_command=cmd,
        summary="Requested UI view refresh.",
    )


SPEC: ActionSpec[UIControlInput, UIControlSettings, UIControlOutput] = ActionSpec(
    manifest=load_manifest(_TOOL_DIR / "manifest.toml"),
    input_model=UIControlInput,
    settings_model=UIControlSettings,
    output_model=UIControlOutput,
    execute_fn=execute,
    readme_path=_TOOL_DIR / "README.md",
)
