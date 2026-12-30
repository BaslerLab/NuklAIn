#!/usr/bin/env python3
"""Export Pydantic JSON schemas and TypeScript interfaces for packages/ui.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

from nuklain.agent.fred import (
    AssistantDoneEvent,
    JournalTxEvent,
    LLMProfile,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    ToolCallStartedEvent,
    UICommandEvent,
    UISettingsUpdatedEvent,
    WorkspaceContext,
)
from nuklain.config import canonical_json_dumps
from nuklain.history.protocol import CloningProtocol, PedigreeGraph, ProvenanceSpan
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.journal import JournalEntry
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.spec import ScientificSource, ToolManifest
from nuklain.render.scene_graph import FigureSceneGraph
from nuklain.storage.protocols import ExecutionLogRecord
from nuklain.ui_config import UiConfigBundle
from nuklain.wizards.schema import WizardDefinition, WizardManifest, WizardRunResult
from pydantic import BaseModel


def _schema_to_ts_type(schema: dict[str, Any]) -> tuple[str, bool]:
    """Convert a JSON Schema node to `(ts_type_str, is_nullable)`."""
    if "$ref" in schema:
        ref_name = str(schema["$ref"]).rsplit("/", 1)[-1]
        return f"{ref_name}TS", False

    if "const" in schema:
        return json.dumps(schema["const"]), False

    if "enum" in schema:
        enum_vals = [json.dumps(v) for v in schema["enum"]]
        is_null = any(v is None for v in schema["enum"])
        return " | ".join(enum_vals), is_null

    if "anyOf" in schema:
        variants: list[str] = []
        is_null = False
        for sub in schema["anyOf"]:
            if not isinstance(sub, dict):
                continue
            sub_ts, sub_null = _schema_to_ts_type(sub)
            if sub.get("type") == "null":
                is_null = True
            elif sub_null:
                is_null = True
            if sub_ts not in variants:
                variants.append(sub_ts)
        return (" | ".join(variants) if variants else "unknown"), is_null

    json_type = schema.get("type")
    if json_type == "null":
        return "null", True
    if json_type in {"integer", "number"}:
        return "number", False
    if json_type == "string":
        return "string", False
    if json_type == "boolean":
        return "boolean", False
    if json_type == "array":
        prefix_items = schema.get("prefixItems")
        if isinstance(prefix_items, list):
            parts = [_schema_to_ts_type(item)[0] for item in prefix_items if isinstance(item, dict)]
            return f"[{', '.join(parts)}]", False
        items = schema.get("items")
        if isinstance(items, dict):
            item_ts, _ = _schema_to_ts_type(items)
            if " | " in item_ts:
                return f"Array<{item_ts}>", False
            return f"{item_ts}[]", False
        return "unknown[]", False
    if json_type == "object":
        add_props = schema.get("additionalProperties")
        if isinstance(add_props, dict):
            val_ts, _ = _schema_to_ts_type(add_props)
            return f"Record<string, {val_ts}>", False
        return "Record<string, unknown>", False

    return "unknown", False


def _render_ts_interface(
    ts_name: str,
    schema: dict[str, Any],
    *,
    doc: str | None = None,
) -> str:
    """Render one clean `export interface <Name>TS` block from a JSON Schema object."""
    lines: list[str] = []
    comment = doc or schema.get("description")
    if isinstance(comment, str) and comment.strip():
        clean_comment = " ".join(comment.strip().splitlines())
        lines.append(f"/** {clean_comment} */")
    lines.append(f"export interface {ts_name} {{")
    props = schema.get("properties", {})
    if isinstance(props, dict):
        for prop_name, prop_schema in props.items():
            if not isinstance(prop_schema, dict):
                continue
            ts_type, is_nullable = _schema_to_ts_type(prop_schema)
            opt = "?" if is_nullable else ""
            lines.append(f"  {prop_name}{opt}: {ts_type};")
    lines.append("}")
    return "\n".join(lines)


def _collect_interfaces_from_model(
    model_cls: type[BaseModel],
    *,
    root_ts_name: str,
    def_order: list[str] | None = None,
    seen_defs: set[str] | None = None,
) -> list[str]:
    """Render `$defs` sub-interfaces and root interface for a Pydantic model."""
    schema = model_cls.model_json_schema(by_alias=True)
    defs = schema.get("$defs", {})
    seen = seen_defs if seen_defs is not None else set()
    blocks: list[str] = []

    if isinstance(defs, dict):
        names = def_order if def_order is not None else sorted(defs.keys())
        for def_name in names:
            if def_name in seen or def_name not in defs:
                continue
            def_schema = defs[def_name]
            if isinstance(def_schema, dict):
                seen.add(def_name)
                blocks.append(_render_ts_interface(f"{def_name}TS", def_schema))
        for def_name in sorted(defs.keys()):
            if def_name in seen:
                continue
            def_schema = defs[def_name]
            if isinstance(def_schema, dict):
                seen.add(def_name)
                blocks.append(_render_ts_interface(f"{def_name}TS", def_schema))

    blocks.append(_render_ts_interface(root_ts_name, schema))
    seen.add(model_cls.__name__)
    return blocks


def _build_ts_interfaces() -> str:
    """Build deterministic TypeScript interfaces matching backend models & daemon IPC."""
    blocks: list[str] = []
    seen_defs: set[str] = set()

    # 1. SequenceRecord & nested models
    blocks.extend(
        _collect_interfaces_from_model(
            SequenceRecord,
            root_ts_name="SequenceRecordTS",
            def_order=[
                "Feature",
                "Primer",
                "Structure3DRef",
                "HistoryPatch",
                "HistoryNode",
                "AncestorRef",
                "CurrentState",
            ],
            seen_defs=seen_defs,
        )
    )

    # 2. WorkspaceContext & OpenedConstructSummary
    blocks.extend(
        _collect_interfaces_from_model(
            WorkspaceContext,
            root_ts_name="WorkspaceContextTS",
            def_order=["OpenedConstructSummary"],
            seen_defs=seen_defs,
        )
    )

    # 3. ToolManifestSummaryTS & ScientificSourceTS (from GET /api/tools)
    sci_schema = ScientificSource.model_json_schema(by_alias=True)
    blocks.append(_render_ts_interface("ScientificSourceTS", sci_schema))
    manifest_schema = ToolManifest.model_json_schema(by_alias=True)
    ui_view_schema = manifest_schema.get("properties", {}).get("ui_view", {"type": "string"})
    ui_view_ts, _ = _schema_to_ts_type(ui_view_schema if isinstance(ui_view_schema, dict) else {})
    blocks.append(
        "\n".join(
            [
                "/** Tool entry returned by `GET /api/tools`. */",
                "export interface ToolManifestSummaryTS {",
                "  tool_id: string;",
                "  cli_name: string;",
                "  version: string;",
                "  category: string;",
                "  summary: string;",
                "  deterministic: boolean;",
                f"  ui_view: {ui_view_ts};",
                "  is_plugin: boolean;",
                "  scientific_sources: ScientificSourceTS[];",
                "  input_schema: Record<string, unknown>;",
                "  settings_schema: Record<string, unknown>;",
                "  output_schema: Record<string, unknown>;",
                "}",
            ]
        )
    )

    # 4. LLMProfileSummaryTS (from GET /api/fred/profiles)
    blocks.append(
        "\n".join(
            [
                "/** Sanitized LLM profile summary returned by `GET /api/fred/profiles`. */",
                "export interface LLMProfileSummaryTS {",
                "  name: string;",
                "  base_url: string;",
                "  model: string;",
                "  temperature: number;",
                "  max_tokens: number;",
                "  max_steps: number;",
                "  has_api_key: boolean;",
                "}",
            ]
        )
    )

    # 5. Fred stream & WebSocket control events
    blocks.append(
        _render_ts_interface(
            "ThinkingDeltaEventTS",
            ThinkingDeltaEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "ReasoningDeltaEventTS",
            ReasoningDeltaEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "ToolCallStartedEventTS",
            ToolCallStartedEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "ToolCallFinishedEventTS",
            ToolCallFinishedEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "UICommandEventTS",
            UICommandEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "UISettingsUpdatedEventTS",
            UISettingsUpdatedEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "JournalTxEventTS",
            JournalTxEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        _render_ts_interface(
            "AssistantDoneEventTS",
            AssistantDoneEvent.model_json_schema(by_alias=True),
        )
    )
    blocks.append(
        "\n".join(
            [
                "/** Union of streamed events and control acknowledgements emitted over `/ws/fred`. */",
                "export type FredStreamEventTS =",
                "  | ThinkingDeltaEventTS",
                "  | ReasoningDeltaEventTS",
                "  | ToolCallStartedEventTS",
                "  | ToolCallFinishedEventTS",
                "  | UICommandEventTS",
                "  | UISettingsUpdatedEventTS",
                "  | JournalTxEventTS",
                "  | AssistantDoneEventTS",
                '  | { type: "pong" }',
                '  | { type: "stopped" }',
                '  | { type: "reset_ok" }',
                '  | { type: "sync_ack"; open_construct_ids: string[] }',
                '  | { type: "profile_set"; profile: string; model?: string }',
                '  | { type: "reverted"; checkpoint_id?: string | null; restored: SequenceRecordTS[] }',
                '  | { type: "journal_reverted"; tx_id: string; entry: JournalEntryTS }',
                '  | { type: "construct_updated"; record: SequenceRecordTS }',
                '  | { type: "agent_set"; active_agent: string; driver?: string }',
                '  | { type: "error"; detail: string };',
            ]
        )
    )

    # 6. FigureSceneGraph & geometry primitives
    blocks.extend(
        _collect_interfaces_from_model(
            FigureSceneGraph,
            root_ts_name="FigureSceneGraphTS",
            def_order=[
                "Point2D",
                "BoundingBox",
                "PlacedLabel",
                "LeaderPolyline",
                "TrackRing",
                "CircularArcFeature",
                "LinearArrowFeature",
                "TickMark",
                "EnzymeCallout",
                "PrimerArrow",
                "SequenceRow",
                "GelBand",
                "GelLane",
                "LayoutDiagnostics",
            ],
            seen_defs=seen_defs,
        )
    )

    # 7. Wave 4/5 plain-text UI config, cloning wizards, ChangeJournal, Agents & Pedigree schemas
    blocks.extend(
        _collect_interfaces_from_model(
            UiConfigBundle,
            root_ts_name="UiConfigBundleTS",
            def_order=[
                "LayoutSettings",
                "FredUiSettings",
                "SequenceViewSettings",
                "PrimerRenderingSettings",
                "CircularMapSettings",
                "LinearMapSettings",
                "NotificationSettings",
                "FredGuardSettings",
                "PaletteSettings",
                "KeybindingsConfig",
            ],
            seen_defs=seen_defs,
        )
    )
    blocks.append(
        "\n".join(
            [
                "/** Runtime status summary for a declarative `.md` agent (`GET /api/agents`). */",
                "export interface AgentStatusSummaryTS {",
                "  name: string;",
                "  title: string;",
                "  description: string;",
                '  driver: "openai_compat" | "cli_agent";',
                '  sandbox: "bwrap" | "direct";',
                "  profile?: string | null;",
                "  api_key_env?: string | null;",
                "  api_key_present: boolean;",
                "  binary?: string | null;",
                "  binary_available: boolean;",
                "  wrapper_available: boolean;",
                "  attach_mcp: boolean;",
                '  workspace_mode: "active_workspace" | "subfolder";',
                "  subfolder: string;",
                "  ready: boolean;",
                "  path?: string | null;",
                "}",
            ]
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            PedigreeGraph,
            root_ts_name="PedigreeGraphTS",
            def_order=["PedigreeNode", "PedigreeEdge"],
            seen_defs=seen_defs,
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            ProvenanceSpan,
            root_ts_name="ProvenanceSpanTS",
            seen_defs=seen_defs,
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            CloningProtocol,
            root_ts_name="CloningProtocolTS",
            def_order=["ProtocolStep"],
            seen_defs=seen_defs,
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            WizardManifest,
            root_ts_name="WizardManifestTS",
            def_order=[
                "WizardFieldSpec",
                "WizardStepSpec",
                "WizardPipelineStepSpec",
                "WizardOutputSpec",
                "WizardSettingRule",
            ],
            seen_defs=seen_defs,
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            WizardDefinition,
            root_ts_name="WizardDefinitionTS",
            seen_defs=seen_defs,
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            WizardRunResult,
            root_ts_name="WizardRunResultTS",
            seen_defs=seen_defs,
        )
    )
    blocks.extend(
        _collect_interfaces_from_model(
            JournalEntry,
            root_ts_name="JournalEntryTS",
            def_order=["JournalMutation"],
            seen_defs=seen_defs,
        )
    )

    return "\n\n".join(blocks)


def generate_schemas(repo_root: Path) -> Path:
    """Write deterministic TypeScript/JSON-schema exports for frontend consumption."""
    out_path = repo_root / "packages" / "ui" / "src" / "generated" / "schemas.ts"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    seq_schema = json.loads(canonical_json_dumps(SequenceRecord.model_json_schema()))
    log_schema = json.loads(canonical_json_dumps(ExecutionLogRecord.model_json_schema()))
    ws_schema = json.loads(canonical_json_dumps(WorkspaceContext.model_json_schema()))
    fig_schema = json.loads(canonical_json_dumps(FigureSceneGraph.model_json_schema()))
    llm_schema = json.loads(canonical_json_dumps(LLMProfile.model_json_schema()))
    ui_cfg_schema = json.loads(canonical_json_dumps(UiConfigBundle.model_json_schema()))
    wizard_manifest_schema = json.loads(canonical_json_dumps(WizardManifest.model_json_schema()))
    wizard_result_schema = json.loads(canonical_json_dumps(WizardRunResult.model_json_schema()))
    journal_schema = json.loads(canonical_json_dumps(JournalEntry.model_json_schema()))

    interfaces_ts = _build_ts_interfaces()

    content = (
        f"// Auto-generated by scripts/generate_ts_schemas.py — DO NOT EDIT BY HAND.\n"
        f"// {ATTRIBUTION}\n\n"
        f"export const ATTRIBUTION = {json.dumps(ATTRIBUTION)} as const;\n\n"
        f"{interfaces_ts}\n\n"
        f"export const SEQUENCE_RECORD_SCHEMA = {json.dumps(seq_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const EXECUTION_LOG_RECORD_SCHEMA = {json.dumps(log_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const WORKSPACE_CONTEXT_SCHEMA = {json.dumps(ws_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const FIGURE_SCENE_GRAPH_SCHEMA = {json.dumps(fig_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const LLM_PROFILE_SCHEMA = {json.dumps(llm_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const UI_CONFIG_BUNDLE_SCHEMA = {json.dumps(ui_cfg_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const WIZARD_MANIFEST_SCHEMA = {json.dumps(wizard_manifest_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const WIZARD_RUN_RESULT_SCHEMA = {json.dumps(wizard_result_schema, indent=2, sort_keys=True)} as const;\n\n"
        f"export const JOURNAL_ENTRY_SCHEMA = {json.dumps(journal_schema, indent=2, sort_keys=True)} as const;\n"
    )
    out_path.write_text(content, encoding="utf-8", newline="\n")
    return out_path


def main() -> int:
    """Entrypoint for exporting TS schema definitions."""
    root = find_repo_root() or Path(__file__).resolve().parent.parent
    out = generate_schemas(root)
    print(f"GENERATED: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
