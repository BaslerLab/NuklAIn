"""Discovery, validation, and TOML settings management for NuklAIn wizards.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import tomllib
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import tomli_w
from pydantic import ValidationError

import nuklain.identity as _identity
from nuklain.identity import ATTRIBUTION
from nuklain.registry.loader import ToolRegistry
from nuklain.resources import resolve_bundled_plugins_dir, resolve_config_dir
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardManifest,
    WizardNotFoundError,
    WizardSettingRule,
    WizardValidationError,
)

BUILTIN_HANDLER_IDS: frozenset[str] = frozenset(
    {
        "pcr_primer",
        "restriction_ligation",
        "gibson_hifi",
        "golden_gate_moclo",
        "mutagenesis_3d",
        "crispr_hdr",
        "sequence_verification",
        "high_throughput_campaign",
        "genome_orf_library",
        "colony_pcr_diagnostic_digest",
        "allelic_exchange_knockout",
        "codon_optimization_synthesis",
        "soe_pcr",
        "multistage_entry_vector",
        "pcr_cloning",
    }
)


def _split_settings_toml(raw: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any], bool]:
    """Extract `(settings, schema, nested_format)` from parsed `settings.toml`."""
    if (
        "settings" in raw
        and isinstance(raw["settings"], dict)
        and set(raw.keys()).issubset({"settings", "schema"})
    ):
        schema_raw = raw.get("schema", {})
        if not isinstance(schema_raw, dict):
            raise WizardValidationError("`[schema]` in settings.toml must be a TOML table")
        return dict(raw["settings"]), dict(schema_raw), True

    schema_raw = {}
    settings_out: dict[str, Any] = {}
    for key, val in raw.items():
        if key in {"schema", "__schema__"} and isinstance(val, dict):
            schema_raw.update(val)
        else:
            settings_out[key] = val
    return settings_out, schema_raw, False


def _validate_single_setting(
    key: str,
    value: Any,
    rule: WizardSettingRule | None,
    baseline_value: Any = None,
) -> list[str]:
    """Validate one setting value against an optional `WizardSettingRule` or baseline type."""
    errors: list[str] = []
    if rule is not None:
        expected = rule.type
        if expected == "boolean":
            if not isinstance(value, bool):
                errors.append(f"Setting '{key}' must be a boolean, got {type(value).__name__}")
                return errors
        elif expected == "integer":
            if isinstance(value, bool) or not isinstance(value, int):
                errors.append(f"Setting '{key}' must be an integer, got {type(value).__name__}")
                return errors
        elif expected == "number":
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                errors.append(f"Setting '{key}' must be a number, got {type(value).__name__}")
                return errors
        elif expected == "string":
            if not isinstance(value, str):
                errors.append(f"Setting '{key}' must be a string, got {type(value).__name__}")
                return errors
        elif expected == "array":
            if not isinstance(value, list):
                errors.append(f"Setting '{key}' must be a list, got {type(value).__name__}")
                return errors
        elif expected == "object":
            if not isinstance(value, dict):
                errors.append(f"Setting '{key}' must be a mapping, got {type(value).__name__}")
                return errors

        if isinstance(value, (int, float)) and not isinstance(value, bool):
            if rule.min is not None and float(value) < rule.min:
                errors.append(f"Setting '{key}'={value} is below minimum {rule.min}")
            if rule.max is not None and float(value) > rule.max:
                errors.append(f"Setting '{key}'={value} exceeds maximum {rule.max}")

        if rule.options and value not in rule.options:
            errors.append(f"Setting '{key}'={value!r} must be one of {rule.options}")
        return errors

    if baseline_value is not None:
        if isinstance(baseline_value, bool):
            if not isinstance(value, bool):
                errors.append(f"Setting '{key}' must remain boolean")
        elif isinstance(baseline_value, int):
            if isinstance(value, bool) or not isinstance(value, int):
                errors.append(f"Setting '{key}' must remain integer")
        elif isinstance(baseline_value, float):
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                errors.append(f"Setting '{key}' must remain numeric")
        elif isinstance(baseline_value, str) and not isinstance(value, str):
            errors.append(f"Setting '{key}' must remain string")
        elif isinstance(baseline_value, list) and not isinstance(value, list):
            errors.append(f"Setting '{key}' must remain list")
    return errors


def validate_settings_values(
    settings: dict[str, Any],
    settings_schema: dict[str, Any],
    baseline: dict[str, Any] | None = None,
) -> list[str]:
    """Validate a settings dictionary against parsed schema rules and baseline defaults."""
    errors: list[str] = []
    allowed_keys: set[str] | None = None
    if settings_schema or baseline:
        allowed_keys = set(settings_schema.keys()) | set((baseline or {}).keys())

    for key, value in settings.items():
        if allowed_keys is not None and key not in allowed_keys:
            errors.append(f"Unknown setting key '{key}'")
            continue
        raw_rule = settings_schema.get(key)
        rule: WizardSettingRule | None = None
        if isinstance(raw_rule, dict):
            try:
                rule = WizardSettingRule.model_validate(raw_rule)
            except ValidationError as exc:
                errors.append(f"Invalid settings_schema rule for '{key}': {exc}")
                continue
        elif isinstance(raw_rule, WizardSettingRule):
            rule = raw_rule
        base_val = baseline.get(key) if baseline else None
        errors.extend(_validate_single_setting(key, value, rule, base_val))
    return errors


def _default_wizards_dirs(repo_root: Path | None = None) -> list[Path]:
    """Resolve default wizard discovery directories honoring `NUKLAIN_WIZARDS_DIR`."""
    env_override = os.environ.get("NUKLAIN_WIZARDS_DIR", "").strip()
    if env_override:
        return [Path(p).expanduser() for p in env_override.split(os.pathsep) if p.strip()]

    if repo_root is not None:
        dirs: list[Path] = [repo_root / "configs" / "wizards"]
        plugins_wizards = repo_root / "plugins" / "wizards"
        if plugins_wizards.is_dir():
            dirs.append(plugins_wizards)
        return dirs

    dirs = []
    cfg_wizards = resolve_config_dir("configs/wizards", env_var=None)
    if cfg_wizards is not None:
        dirs.append(cfg_wizards)
    bundled_plugins = resolve_bundled_plugins_dir()
    if bundled_plugins is not None and (bundled_plugins / "wizards").is_dir():
        dirs.append(bundled_plugins / "wizards")
    if not dirs:
        dirs.append(Path.cwd() / "configs" / "wizards")
    return dirs


class WizardRegistry:
    """Registry discovering, validating, and persisting TOML-backed wizards."""

    def __init__(
        self,
        wizards_dirs: Sequence[Path | str] | None = None,
        *,
        repo_root: Path | None = None,
        tool_registry: ToolRegistry | None = None,
        strict: bool = False,
    ) -> None:
        detected_root = repo_root or _identity.find_repo_root(Path(__file__).resolve())
        self.repo_root: Path = detected_root or Path.cwd()
        if wizards_dirs is not None:
            self.wizards_dirs = [Path(d) for d in wizards_dirs]
        else:
            self.wizards_dirs = _default_wizards_dirs(detected_root)
        self._tool_registry = tool_registry
        self._strict = strict
        self._wizards: dict[str, WizardDefinition] = {}
        self._nested_settings_dirs: set[str] = set()
        self.reload()

    @classmethod
    def discover(
        cls,
        *,
        wizards_dirs: Sequence[Path | str] | None = None,
        repo_root: Path | None = None,
        tool_registry: ToolRegistry | None = None,
        strict: bool = False,
    ) -> WizardRegistry:
        """Discover wizard packages from configured or environment-overridden directories."""
        return cls(
            wizards_dirs=wizards_dirs,
            repo_root=repo_root,
            tool_registry=tool_registry,
            strict=strict,
        )

    def _get_tool_registry(self) -> ToolRegistry:
        if self._tool_registry is None:
            self._tool_registry = ToolRegistry.discover(repo_root=self.repo_root)
        return self._tool_registry

    def validate_wizard_dir(self, path: Path) -> list[str]:
        """Validate a wizard folder, returning human-readable error strings (empty = valid)."""
        errors: list[str] = []
        if not path.is_dir():
            return [f"Wizard path is not a directory: {path}"]

        wizard_toml_path = path / "wizard.toml"
        settings_toml_path = path / "settings.toml"
        readme_path = path / "README.md"

        if not wizard_toml_path.is_file():
            errors.append(f"Missing required file: {wizard_toml_path}")
        if not settings_toml_path.is_file():
            errors.append(f"Missing required file: {settings_toml_path}")
        if not readme_path.is_file():
            errors.append(f"Missing required file: {readme_path}")
        else:
            readme_text = readme_path.read_text(encoding="utf-8")
            if ATTRIBUTION not in readme_text:
                errors.append(f"README.md is missing exact attribution line: {readme_path}")

        if errors and (not wizard_toml_path.is_file() or not settings_toml_path.is_file()):
            return errors

        raw_wizard: dict[str, Any] = {}
        try:
            raw_wizard = tomllib.loads(wizard_toml_path.read_text(encoding="utf-8"))
        except Exception as exc:
            errors.append(f"Invalid TOML in {wizard_toml_path}: {exc}")
            return errors

        settings_schema_from_manifest: dict[str, Any] = {}
        if "settings_schema" in raw_wizard:
            schema_candidate = raw_wizard.pop("settings_schema")
            if not isinstance(schema_candidate, dict):
                errors.append("`[settings_schema]` in wizard.toml must be a TOML table")
            else:
                settings_schema_from_manifest = dict(schema_candidate)

        manifest: WizardManifest | None = None
        try:
            manifest = WizardManifest.model_validate(raw_wizard)
            if manifest.wizard_id != path.name:
                errors.append(
                    f"wizard_id '{manifest.wizard_id}' does not match directory name '{path.name}'"
                )
        except ValidationError as exc:
            errors.append(f"Manifest validation failed in {wizard_toml_path}: {exc}")

        try:
            raw_settings = tomllib.loads(settings_toml_path.read_text(encoding="utf-8"))
            settings_map, schema_from_settings, _ = _split_settings_toml(raw_settings)
            combined_schema = {**schema_from_settings, **settings_schema_from_manifest}
            errors.extend(validate_settings_values(settings_map, combined_schema))
        except Exception as exc:
            errors.append(f"Invalid settings.toml in {settings_toml_path}: {exc}")

        if manifest is not None:
            if manifest.driver == "pipeline":
                tools = self._get_tool_registry()
                for step in manifest.pipeline:
                    if not tools.has(step.tool):
                        errors.append(
                            f"Pipeline step '{step.id}' references unknown tool '{step.tool}'"
                        )
            elif manifest.driver == "builtin":
                handler_id = manifest.handler or manifest.wizard_id
                if handler_id not in BUILTIN_HANDLER_IDS:
                    errors.append(
                        f"Built-in wizard '{manifest.wizard_id}' references unknown handler '{handler_id}'"
                    )

        return errors

    def _load_wizard_dir(self, path: Path) -> WizardDefinition:
        raw_wizard = tomllib.loads((path / "wizard.toml").read_text(encoding="utf-8"))
        schema_from_manifest: dict[str, Any] = {}
        if "settings_schema" in raw_wizard and isinstance(raw_wizard["settings_schema"], dict):
            schema_from_manifest = dict(raw_wizard.pop("settings_schema"))
        manifest = WizardManifest.model_validate(raw_wizard)

        raw_settings = tomllib.loads((path / "settings.toml").read_text(encoding="utf-8"))
        settings_map, schema_from_settings, nested_fmt = _split_settings_toml(raw_settings)
        combined_schema = {**schema_from_settings, **schema_from_manifest}
        if nested_fmt:
            self._nested_settings_dirs.add(manifest.wizard_id)
        else:
            self._nested_settings_dirs.discard(manifest.wizard_id)

        readme_path = path / "README.md"
        return WizardDefinition(
            manifest=manifest,
            settings=settings_map,
            settings_schema=combined_schema,
            dir_path=path,
            readme_path=readme_path if readme_path.is_file() else None,
        )

    def reload(self) -> None:
        """Scan configured wizard directories and populate the in-memory registry."""
        self._wizards.clear()
        self._nested_settings_dirs.clear()
        for base_dir in self.wizards_dirs:
            if not base_dir.is_dir():
                continue
            for entry in sorted(base_dir.iterdir(), key=lambda p: p.name):
                if not entry.is_dir() or entry.name.startswith(".") or entry.name.startswith("__"):
                    continue
                issues = self.validate_wizard_dir(entry)
                if issues:
                    if self._strict:
                        raise WizardValidationError(
                            f"Invalid wizard '{entry.name}': " + "; ".join(issues)
                        )
                    continue
                defn = self._load_wizard_dir(entry)
                self._wizards[defn.manifest.wizard_id] = defn

    def list_wizards(self, category: str | None = None) -> list[WizardDefinition]:
        """Return all valid discovered wizards, optionally filtered by category."""
        items = list(self._wizards.values())
        if category is not None:
            items = [item for item in items if item.manifest.category == category]
        return sorted(items, key=lambda d: d.manifest.wizard_id)

    def has_wizard(self, wizard_id: str) -> bool:
        """Return whether `wizard_id` is registered."""
        return wizard_id in self._wizards

    def get_wizard(self, wizard_id: str) -> WizardDefinition:
        """Return a `WizardDefinition` or raise `WizardNotFoundError`."""
        defn = self._wizards.get(wizard_id)
        if defn is None:
            raise WizardNotFoundError(f"Unknown wizard_id: '{wizard_id}'")
        return defn

    def update_wizard_settings(
        self,
        wizard_id: str,
        patch: dict[str, Any],
    ) -> WizardDefinition:
        """Validate and persist a partial settings update back to `settings.toml`."""
        if not isinstance(patch, dict):
            raise WizardValidationError("Settings patch must be a dictionary")
        defn = self.get_wizard(wizard_id)
        merged = {**defn.settings, **patch}
        errors = validate_settings_values(merged, defn.settings_schema, defn.settings)
        if errors:
            raise WizardValidationError("; ".join(errors))

        settings_path = defn.dir_path / "settings.toml"
        if wizard_id in self._nested_settings_dirs:
            payload: dict[str, Any] = {"settings": merged}
            if defn.settings_schema:
                payload["schema"] = defn.settings_schema
        else:
            payload = merged

        rendered_toml = (
            f"# Settings for NuklAIn wizard '{wizard_id}'\n"
            f"# {ATTRIBUTION}\n\n"
            + tomli_w.dumps(payload)
        )
        settings_path.write_text(rendered_toml, encoding="utf-8")

        updated = self._load_wizard_dir(defn.dir_path)
        self._wizards[wizard_id] = updated
        return updated

    def self_test_all(self) -> dict[str, Any]:
        """Run contract, handler, tool, and metadata self-tests for every discovered wizard."""
        from nuklain.wizards.handlers import BUILTIN_HANDLERS

        reports: list[dict[str, Any]] = []
        seen_dirs: set[Path] = set()

        for base_dir in self.wizards_dirs:
            if not base_dir.is_dir():
                continue
            for entry in sorted(base_dir.iterdir(), key=lambda p: p.name):
                if not entry.is_dir() or entry.name.startswith((".", "__")):
                    continue
                if not (entry / "wizard.toml").is_file():
                    continue
                resolved = entry.resolve()
                if resolved in seen_dirs:
                    continue
                seen_dirs.add(resolved)

                errors = self.validate_wizard_dir(entry)
                meta: dict[str, Any] = {
                    "wizard_id": entry.name,
                    "title": "",
                    "category": "",
                    "version": "",
                    "driver": "",
                    "handler": None,
                    "dir_path": str(entry),
                    "steps_count": 0,
                    "fields_count": 0,
                    "outputs_count": 0,
                    "settings_keys": [],
                    "tags": [],
                    "has_readme": (entry / "README.md").is_file(),
                }

                if not errors:
                    try:
                        defn = self._load_wizard_dir(entry)
                        manifest = defn.manifest
                        meta.update(
                            {
                                "wizard_id": manifest.wizard_id,
                                "title": manifest.title,
                                "category": manifest.category,
                                "version": manifest.version,
                                "driver": manifest.driver,
                                "handler": manifest.handler,
                                "steps_count": len(manifest.steps),
                                "fields_count": len(manifest.fields),
                                "outputs_count": len(manifest.outputs),
                                "settings_keys": sorted(defn.settings.keys()),
                                "tags": list(manifest.tags),
                            }
                        )
                        if not manifest.outputs:
                            errors.append("Wizard manifest must declare at least one [[outputs]] entry")
                        if manifest.driver == "builtin":
                            handler_id = manifest.handler or manifest.wizard_id
                            if handler_id not in BUILTIN_HANDLERS:
                                errors.append(
                                    f"Built-in handler '{handler_id}' is not registered in BUILTIN_HANDLERS"
                                )
                        else:
                            tools = self._get_tool_registry()
                            for pipe_step in manifest.pipeline:
                                if not tools.has(pipe_step.tool):
                                    errors.append(
                                        f"Pipeline step '{pipe_step.id}' references missing tool '{pipe_step.tool}'"
                                    )
                        if defn.readme_path is None or not defn.readme_path.is_file():
                            errors.append("Missing README.md documentation")
                        else:
                            readme_body = defn.readme_path.read_text(encoding="utf-8").strip()
                            if len(readme_body) <= len(ATTRIBUTION):
                                errors.append("README.md lacks documentation content beyond attribution")
                        setting_errs = validate_settings_values(
                            defn.settings, defn.settings_schema, defn.settings
                        )
                        errors.extend(setting_errs)
                    except Exception as exc:
                        errors.append(f"Metadata load failed: {exc}")

                reports.append(
                    {
                        **meta,
                        "ok": len(errors) == 0,
                        "errors": errors,
                    }
                )

        passed = sum(1 for item in reports if item["ok"])
        failed = len(reports) - passed
        return {
            "ok": len(reports) > 0 and failed == 0,
            "total": len(reports),
            "passed": passed,
            "failed": failed,
            "wizards": reports,
        }
