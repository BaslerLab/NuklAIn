"""Execution engine for built-in and declarative TOML pipeline wizards.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
import time
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

from pydantic import BaseModel

from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError, run_tool
from nuklain.registry.spec import ActionContext
from nuklain.wizards.handlers import (
    BUILTIN_HANDLERS,
    _normalize_actor,
    _resolve_construct,
    _serialize_tool_payload,
)
from nuklain.wizards.registry import WizardRegistry, validate_settings_values
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardFieldSpec,
    WizardNotFoundError,
    WizardRunMode,
    WizardRunRequest,
    WizardRunResult,
    WizardStatus,
    WizardValidationError,
)

_WHOLE_VAR_RE = re.compile(r"^\$\{([A-Za-z0-9_.]+)\}$")
_INLINE_VAR_RE = re.compile(r"\$\{([A-Za-z0-9_.]+)\}")

JournalHookFn = Callable[[WizardRunRequest, WizardRunResult], str | None]


def _lookup_path(root: Mapping[str, Any], dotted: str) -> tuple[bool, Any]:
    """Resolve a dotted path across nested dicts, BaseModels, sequences, and objects."""
    parts = dotted.split(".")
    cur: Any = root
    for part in parts:
        if cur is None:
            return False, None
        if isinstance(cur, Mapping):
            if part not in cur:
                return False, None
            cur = cur[part]
        elif isinstance(cur, (list, tuple)) and part.isdigit():
            idx = int(part)
            if idx < 0 or idx >= len(cur):
                return False, None
            cur = cur[idx]
        elif hasattr(cur, part):
            cur = getattr(cur, part)
        else:
            return False, None
    return True, cur


def _substitute_variables(value: Any, ctx_map: Mapping[str, Any]) -> Any:
    """Recursively substitute `${inputs.*}`, `${settings.*}`, and `${steps.*.*}` expressions."""
    if isinstance(value, str):
        whole_match = _WHOLE_VAR_RE.match(value.strip())
        if whole_match:
            found, resolved = _lookup_path(ctx_map, whole_match.group(1))
            if not found:
                raise WizardValidationError(
                    f"Unresolved pipeline variable '${{{whole_match.group(1)}}}'"
                )
            return resolved

        def _repl(match: re.Match[str]) -> str:
            found, resolved = _lookup_path(ctx_map, match.group(1))
            if not found:
                raise WizardValidationError(
                    f"Unresolved pipeline variable '${{{match.group(1)}}}'"
                )
            return "" if resolved is None else str(resolved)

        return _INLINE_VAR_RE.sub(_repl, value)

    if isinstance(value, list):
        return [_substitute_variables(item, ctx_map) for item in value]
    if isinstance(value, dict):
        return {k: _substitute_variables(v, ctx_map) for k, v in value.items()}
    return value


def _evaluate_when(expr: str | None, ctx_map: Mapping[str, Any]) -> bool:
    """Safely evaluate declarative `when` guard expressions without `eval`."""
    if expr is None or not expr.strip():
        return True
    cleaned = expr.strip()

    negate = False
    if cleaned.startswith("!"):
        negate = True
        cleaned = cleaned[1:].strip()
    elif cleaned.startswith("not "):
        negate = True
        cleaned = cleaned[4:].strip()

    for op in ("==", "!="):
        if op in cleaned:
            lhs_raw, rhs_raw = cleaned.split(op, 1)
            lhs_found, lhs_val = _lookup_path(ctx_map, lhs_raw.strip())
            if not lhs_found:
                lhs_val = None
            rhs_str = rhs_raw.strip().strip("'\"")
            if rhs_str.lower() == "true":
                rhs_val: Any = True
            elif rhs_str.lower() == "false":
                rhs_val = False
            elif rhs_str.lower() in {"none", "null"}:
                rhs_val = None
            else:
                rhs_val = rhs_str
            result = (lhs_val == rhs_val) if op == "==" else (lhs_val != rhs_val)
            return (not result) if negate else result

    found, val = _lookup_path(ctx_map, cleaned)
    truthy = bool(found and val)
    return (not truthy) if negate else truthy


def _validate_field_value(field: WizardFieldSpec, value: Any) -> Any:
    """Validate and coerce one wizard input value against its `WizardFieldSpec`."""
    is_missing = value is None or value == "" or (isinstance(value, (list, dict)) and len(value) == 0)
    if is_missing:
        if field.required:
            raise WizardValidationError(f"Missing required field '{field.id}' ({field.label})")
        return value

    if field.type == "boolean":
        if isinstance(value, bool):
            return value
        if isinstance(value, str) and value.lower() in {"true", "false"}:
            return value.lower() == "true"
        raise WizardValidationError(f"Field '{field.id}' must be boolean")

    if field.type == "integer":
        if isinstance(value, bool):
            raise WizardValidationError(f"Field '{field.id}' must be an integer, not boolean")
        try:
            coerced = int(value)
        except (TypeError, ValueError) as exc:
            raise WizardValidationError(f"Field '{field.id}' must be an integer") from exc
        if isinstance(value, float) and not value.is_integer():
            raise WizardValidationError(f"Field '{field.id}' must be an integer")
        if field.min is not None and coerced < field.min:
            raise WizardValidationError(
                f"Field '{field.id}'={coerced} is below minimum {field.min}"
            )
        if field.max is not None and coerced > field.max:
            raise WizardValidationError(
                f"Field '{field.id}'={coerced} exceeds maximum {field.max}"
            )
        return coerced

    if field.type == "number":
        if isinstance(value, bool):
            raise WizardValidationError(f"Field '{field.id}' must be numeric, not boolean")
        try:
            num = float(value)
        except (TypeError, ValueError) as exc:
            raise WizardValidationError(f"Field '{field.id}' must be numeric") from exc
        if field.min is not None and num < field.min:
            raise WizardValidationError(f"Field '{field.id}'={num} is below minimum {field.min}")
        if field.max is not None and num > field.max:
            raise WizardValidationError(f"Field '{field.id}'={num} exceeds maximum {field.max}")
        return num

    if field.type == "select":
        val_str = str(value)
        if field.options and val_str not in field.options:
            raise WizardValidationError(
                f"Field '{field.id}'={val_str!r} must be one of {field.options}"
            )
        return val_str

    if field.type == "multiselect":
        if isinstance(value, (list, tuple)):
            items = [str(it).strip() for it in value if str(it).strip()]
        elif isinstance(value, str):
            items = [s.strip() for s in value.split(",") if s.strip()]
        else:
            items = [str(value).strip()]
        if field.options:
            bad = [it for it in items if it not in field.options]
            if bad:
                raise WizardValidationError(
                    f"Field '{field.id}' has unsupported option(s) {bad}; expected subset of {field.options}"
                )
        return items

    return value


def _try_optional_journal(
    request: WizardRunRequest,
    result: WizardRunResult,
    *,
    workspace_root: Path | None = None,
) -> str | None:
    """Attempt lazy journal recording if optional `nuklain.journal` exists."""
    try:
        import nuklain.journal as journal_mod
    except ImportError:
        return None
    record_fn = getattr(journal_mod, "record_wizard_run", None)
    if callable(record_fn):
        tx = record_fn(request, result, workspace_root=workspace_root)
        return str(tx) if tx is not None else None
    return None


class WizardEngine:
    """Coordinator validating inputs/settings and running built-in or pipeline wizards."""

    def __init__(
        self,
        registry: WizardRegistry | None = None,
        *,
        tool_registry: ToolRegistry | None = None,
        journal_hook: JournalHookFn | None = None,
    ) -> None:
        self.registry = registry or WizardRegistry.discover(tool_registry=tool_registry)
        self.tool_registry = tool_registry or self.registry._get_tool_registry()
        self._journal_hook = journal_hook

    def prepare_inputs_and_settings(
        self,
        defn: WizardDefinition,
        request: WizardRunRequest,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        """Apply field defaults, validate inputs, and validate merged settings overrides."""
        merged_settings = {**defn.settings, **request.settings_overrides}
        setting_errors = validate_settings_values(
            merged_settings,
            defn.settings_schema,
            defn.settings,
        )
        if setting_errors:
            raise WizardValidationError("; ".join(setting_errors))

        raw_inputs = dict(request.inputs)
        # Auto-bind active construct when a single required construct field is omitted
        required_construct_fields = [
            f for f in defn.manifest.fields if f.type == "construct" and f.required
        ]
        if (
            len(required_construct_fields) == 1
            and request.active_construct_id
            and request.active_construct_id in request.open_records
        ):
            fid = required_construct_fields[0].id
            if raw_inputs.get(fid) in (None, ""):
                raw_inputs[fid] = request.active_construct_id

        validated_inputs: dict[str, Any] = dict(raw_inputs)
        for field in defn.manifest.fields:
            val = raw_inputs.get(field.id, field.default)
            validated_inputs[field.id] = _validate_field_value(field, val)

        return validated_inputs, merged_settings

    def validate_request(self, request: WizardRunRequest) -> list[str]:
        """Validate a run request without executing tools, returning human-readable errors."""
        try:
            defn = self.registry.get_wizard(request.wizard_id)
            self.prepare_inputs_and_settings(defn, request)
        except (WizardNotFoundError, WizardValidationError) as exc:
            return [str(exc)]
        return []

    def _run_pipeline_wizard(
        self,
        defn: WizardDefinition,
        request: WizardRunRequest,
        inputs: dict[str, Any],
        settings: dict[str, Any],
        preview: bool,
    ) -> WizardRunResult:
        """Execute a declarative `driver = "pipeline"` TOML wizard step-by-step."""
        resolved_inputs = dict(inputs)
        for field in defn.manifest.fields:
            if field.type == "construct" and resolved_inputs.get(field.id) not in (None, ""):
                resolved_inputs[field.id] = _resolve_construct(
                    resolved_inputs[field.id],
                    open_records=request.open_records,
                    active_construct_id=request.active_construct_id,
                    field_label=field.id,
                    fallback_id=field.id,
                )

        steps_store: dict[str, Any] = {}
        step_logs: list[dict[str, Any]] = []
        constructs: list[dict[str, Any]] = []
        tables: list[dict[str, Any]] = []
        gel_lanes: list[dict[str, Any]] = []
        all_warnings: list[str] = []
        metrics: dict[str, Any] = {"preview": preview, "mode": request.mode}
        actor = _normalize_actor(request.actor)
        ctx = ActionContext(workspace_root=self.registry.repo_root, surface="python")

        for step in defn.manifest.pipeline:
            ctx_map = {
                "inputs": resolved_inputs,
                "settings": settings,
                "steps": steps_store,
            }
            if not _evaluate_when(step.when, ctx_map):
                step_logs.append(
                    {"step_id": step.id, "tool": step.tool, "status": "skipped", "reason": step.when}
                )
                continue

            spec = self.tool_registry.get(step.tool)
            substituted = _substitute_variables(step.args, ctx_map)
            if not isinstance(substituted, dict):
                raise WizardValidationError(
                    f"Pipeline step '{step.id}' args must resolve to a dictionary"
                )
            if "actor" in spec.input_model.model_fields and "actor" not in substituted:
                substituted["actor"] = actor

            tool_setting_keys = set(spec.settings_model.model_fields.keys())
            tool_settings = {k: v for k, v in settings.items() if k in tool_setting_keys}

            try:
                res = run_tool(
                    step.tool,
                    _serialize_tool_payload(substituted),
                    settings_overrides=tool_settings or None,
                    ctx=ctx,
                    registry=self.tool_registry,
                )
            except BiologicalFailureError as exc:
                step_logs.append(
                    {"step_id": step.id, "tool": step.tool, "status": "error", "error": str(exc)}
                )
                raise WizardValidationError(str(exc)) from exc
            except Exception as exc:
                step_logs.append(
                    {"step_id": step.id, "tool": step.tool, "status": "error", "error": str(exc)}
                )
                raise WizardValidationError(f"Pipeline step '{step.id}' failed: {exc}") from exc

            out_obj = res.output
            out_dict = out_obj.model_dump(mode="json") if isinstance(out_obj, BaseModel) else out_obj
            steps_store[step.id] = out_obj
            if step.save_as:
                steps_store[step.save_as] = out_obj

            step_logs.append(
                {
                    "step_id": step.id,
                    "tool": step.tool,
                    "status": res.status,
                    "warnings": list(res.warnings),
                }
            )
            all_warnings.extend(res.warnings)

            # Harvest structured outputs cleanly
            rec_attr = getattr(out_obj, "record", None)
            if isinstance(rec_attr, SequenceRecord):
                constructs.append(rec_attr.model_dump(mode="json"))

            lanes_attr = getattr(out_obj, "gel_lanes", None)
            if isinstance(lanes_attr, list) and lanes_attr:
                gel_lanes.extend(
                    lane.model_dump(mode="json") if isinstance(lane, BaseModel) else lane
                    for lane in lanes_attr
                )

            if isinstance(out_dict, dict):
                for table_key in ("pairs", "candidates", "fragments", "junctions"):
                    rows_candidate = out_dict.get(table_key)
                    if (
                        isinstance(rows_candidate, list)
                        and rows_candidate
                        and isinstance(rows_candidate[0], dict)
                    ):
                        # Keep flat scalar/short columns for summary table readability
                        cols = [
                            k
                            for k, v in rows_candidate[0].items()
                            if not isinstance(v, (dict, list)) or k in {"forward", "reverse"}
                        ]
                        flat_rows = [
                            {c: r.get(c) for c in cols}
                            for r in rows_candidate[:25]
                        ]
                        tables.append(
                            {
                                "id": f"{step.id}_{table_key}",
                                "title": f"{step.id}: {table_key}",
                                "columns": cols,
                                "rows": flat_rows,
                            }
                        )
                scalar_metrics = {
                    k: v
                    for k, v in out_dict.items()
                    if isinstance(v, (int, float, str, bool))
                }
                metrics[step.save_as or step.id] = scalar_metrics

        metrics["warnings"] = all_warnings
        status: WizardStatus = "warning" if all_warnings else "ok"
        return WizardRunResult(
            wizard_id=defn.manifest.wizard_id,
            status=status,
            summary=(
                f"Executed declarative pipeline wizard '{defn.manifest.title}' "
                f"across {len(step_logs)} step(s)."
            ),
            inputs=dict(inputs),
            settings_used=dict(settings),
            constructs=constructs,
            tables=tables,
            gel_lanes=gel_lanes,
            metrics=metrics,
            step_logs=step_logs,
        )

    def _execute(self, request: WizardRunRequest, *, preview: bool) -> WizardRunResult:
        t0 = time.perf_counter()
        if preview:
            effective_mode: WizardRunMode = (
                "pilot_one" if request.mode == "pilot_one" else "preview"
            )
            effective_preview = True
        else:
            effective_mode = request.mode
            effective_preview = effective_mode in {"preview", "pilot_one"}

        effective_request = (
            request
            if request.mode == effective_mode
            else request.model_copy(update={"mode": effective_mode})
        )

        try:
            defn = self.registry.get_wizard(effective_request.wizard_id)
            inputs, settings = self.prepare_inputs_and_settings(defn, effective_request)

            if defn.manifest.driver == "pipeline":
                result = self._run_pipeline_wizard(
                    defn, effective_request, inputs, settings, effective_preview
                )
            else:
                handler_id = defn.manifest.handler or defn.manifest.wizard_id
                handler = BUILTIN_HANDLERS.get(handler_id)
                if handler is None:
                    raise WizardValidationError(
                        f"No built-in wizard handler registered for '{handler_id}'"
                    )
                result = handler(
                    defn,
                    effective_request,
                    inputs,
                    settings,
                    self.tool_registry,
                    self.registry.repo_root,
                    effective_preview,
                )
        except (WizardNotFoundError, WizardValidationError, BiologicalFailureError, ValueError) as exc:
            elapsed = round((time.perf_counter() - t0) * 1000.0, 2)
            return WizardRunResult(
                wizard_id=effective_request.wizard_id,
                status="error",
                summary=str(exc),
                inputs=dict(effective_request.inputs),
                settings_used=dict(effective_request.settings_overrides),
                metrics={"errors": [str(exc)], "preview": effective_preview, "mode": effective_mode},
                step_logs=[{"step_id": "validate", "status": "error", "error": str(exc)}],
                duration_ms=elapsed,
            )

        elapsed = round((time.perf_counter() - t0) * 1000.0, 2)
        result.duration_ms = elapsed
        result.metrics.setdefault("mode", effective_mode)
        result.metrics.setdefault("preview", effective_preview)

        if effective_request.record_journal and not effective_preview:
            if self._journal_hook is not None:
                result.tx_id = self._journal_hook(effective_request, result)
            else:
                result.tx_id = _try_optional_journal(
                    effective_request, result, workspace_root=self.registry.repo_root
                )

        return result

    def preview(self, request: WizardRunRequest) -> WizardRunResult:
        """Dry-run validation and in-memory preview without side-effect writes or journaling."""
        return self._execute(request, preview=True)

    def run(self, request: WizardRunRequest) -> WizardRunResult:
        """Validate, execute, and optionally journal a wizard run."""
        return self._execute(request, preview=False)
