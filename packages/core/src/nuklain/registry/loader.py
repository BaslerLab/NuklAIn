"""Dynamic 5-file tool and plugin auto-discovery and contract verification for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import importlib
import importlib.util
import re
import sys
import tempfile
import time
import tomllib
import types
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import nuklain.identity as _identity
from nuklain.identity import ATTRIBUTION
from nuklain.registry.spec import ActionSpec, ToolManifest
from nuklain.resources import resolve_bundled_plugins_dir

ToolSourceKind = Literal["builtin", "plugin"]

REQUIRED_README_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"^#{1,6}\s+.*(purpose|scope|overview)", re.IGNORECASE | re.MULTILINE),
    re.compile(r"^#{1,6}\s+.*scientific", re.IGNORECASE | re.MULTILINE),
    re.compile(r"^#{1,6}\s+.*settings", re.IGNORECASE | re.MULTILINE),
    re.compile(r"^#{1,6}\s+.*example", re.IGNORECASE | re.MULTILINE),
)


class ToolNotFoundError(KeyError):
    """Raised when a requested tool or plugin ID is not registered."""


class ToolContractError(ValueError):
    """Raised when a tool or plugin violates the 5-file NuklAIn contract."""


@dataclass(frozen=True)
class RegisteredTool:
    """Registry entry combining an `ActionSpec` with discovery provenance."""

    spec: ActionSpec[Any, Any, Any]
    source: ToolSourceKind = "builtin"
    tool_dir: Path | None = None


def load_manifest(manifest_path: Path) -> ToolManifest:
    """Load and validate a tool or plugin `manifest.toml`."""
    raw = tomllib.loads(manifest_path.read_text(encoding="utf-8"))
    return ToolManifest.model_validate(raw)


def _import_tool_module(tool_dir: Path) -> types.ModuleType:
    """Import `tool.py` cleanly whether it lives inside core, `plugins/`, or an arbitrary dir."""
    resolved = tool_dir.resolve()
    core_tools_root = Path(__file__).resolve().parent.parent / "tools"
    if resolved.parent == core_tools_root:
        module_name = f"nuklain.tools.{resolved.name}.tool"
        return importlib.import_module(module_name)

    repo_root = _identity.find_repo_root(resolved)
    if repo_root is not None:
        plugins_root = (repo_root / "plugins").resolve()
        if resolved.parent == plugins_root and (plugins_root / "__init__.py").is_file():
            repo_str = str(repo_root)
            if repo_str not in sys.path:
                sys.path.append(repo_str)
            module_name = f"plugins.{resolved.name}.tool"
            return importlib.import_module(module_name)

    # Arbitrary external or temporary plugin directory: create isolated package namespace
    # so relative imports (`from .schema import ...`) resolve reliably.
    digest = hashlib.sha256(str(resolved).encode("utf-8")).hexdigest()[:12]
    pkg_name = f"_nuklain_plugin_{resolved.name}_{digest}"
    if pkg_name not in sys.modules:
        pkg_mod = types.ModuleType(pkg_name)
        pkg_mod.__path__ = [str(resolved)]
        pkg_mod.__package__ = pkg_name
        sys.modules[pkg_name] = pkg_mod

    tool_file = resolved / "tool.py"
    spec = importlib.util.spec_from_file_location(f"{pkg_name}.tool", tool_file)
    if spec is None or spec.loader is None:
        raise ToolContractError(f"Unable to build import spec for {tool_file}")
    module = importlib.util.module_from_spec(spec)
    module.__package__ = pkg_name
    sys.modules[f"{pkg_name}.tool"] = module
    spec.loader.exec_module(module)
    return module


def load_spec_from_dir(tool_dir: Path) -> ActionSpec[Any, Any, Any]:
    """Load an `ActionSpec` from a tool/plugin directory (`manifest.toml` + `schema.py` + `tool.py`)."""
    resolved = tool_dir.resolve()
    manifest_path = resolved / "manifest.toml"
    schema_path = resolved / "schema.py"
    tool_path = resolved / "tool.py"
    readme_path = resolved / "README.md"

    for required in (manifest_path, schema_path, tool_path):
        if not required.is_file():
            raise ToolContractError(f"Missing `{required.name}` in {resolved}")

    manifest = load_manifest(manifest_path)
    module = _import_tool_module(resolved)
    spec_obj = getattr(module, "SPEC", None)
    if not isinstance(spec_obj, ActionSpec):
        raise ToolContractError(f"{tool_path} must export `SPEC` as an `ActionSpec` instance.")

    if spec_obj.manifest.id != manifest.id:
        raise ToolContractError(
            f"Manifest id mismatch in {resolved}: manifest.toml has `{manifest.id}`, "
            f"SPEC has `{spec_obj.manifest.id}`."
        )

    if spec_obj.readme_path is None and readme_path.is_file():
        return ActionSpec(
            manifest=manifest,
            input_model=spec_obj.input_model,
            settings_model=spec_obj.settings_model,
            output_model=spec_obj.output_model,
            execute_fn=spec_obj.execute_fn,
            readme_path=readme_path,
        )
    return spec_obj


def validate_tool_dir(tool_dir: Path) -> list[str]:
    """Validate the full 5-file contract for a tool or plugin directory and return error messages."""
    resolved = tool_dir.resolve()
    errors: list[str] = []

    for filename in ("manifest.toml", "README.md", "README.html", "schema.py", "tool.py"):
        if not (resolved / filename).is_file():
            errors.append(f"Missing required file `{filename}` in {resolved}")
    if not (resolved / "tests").is_dir():
        errors.append(f"Missing required directory `tests/` in {resolved}")

    manifest_path = resolved / "manifest.toml"
    if manifest_path.is_file():
        try:
            manifest = load_manifest(manifest_path)
            if not manifest.scientific_sources:
                errors.append("`manifest.toml` must declare at least one `scientific_sources` entry.")
        except Exception as exc:
            errors.append(f"Invalid `manifest.toml` in {resolved}: {exc}")

    readme_path = resolved / "README.md"
    if readme_path.is_file():
        text = readme_path.read_text(encoding="utf-8")
        if ATTRIBUTION not in text:
            errors.append(f"`README.md` missing mandatory attribution in {resolved}")
        for pattern in REQUIRED_README_PATTERNS:
            if not pattern.search(text):
                errors.append(
                    f"`README.md` missing required section matching /{pattern.pattern}/ in {resolved}"
                )

    if (resolved / "schema.py").is_file() and (resolved / "tool.py").is_file() and manifest_path.is_file():
        try:
            load_spec_from_dir(resolved)
        except Exception as exc:
            errors.append(f"Failed loading `SPEC` from {resolved}: {exc}")

    return errors


def format_tool_docs(spec: ActionSpec[Any, Any, Any], *, tool_dir: Path | None = None) -> str:
    """Return a tool's `README.md` combined with `manifest.toml` bibliographic citations."""
    sections: list[str] = []
    readme = spec.readme_path or (tool_dir / "README.md" if tool_dir is not None else None)
    if readme is not None and readme.is_file():
        sections.append(readme.read_text(encoding="utf-8").rstrip())
    else:
        sections.append(f"# {spec.manifest.id}\n\n{spec.manifest.summary}")

    citation_lines = [
        "## Manifest Metadata & Scientific Citations",
        "",
        f"- **Tool ID:** `{spec.manifest.id}` (CLI: `nkl {spec.manifest.cli_name}`)",
        f"- **Version:** `{spec.manifest.version}`",
        f"- **Category:** `{spec.manifest.category}`",
        f"- **Deterministic:** `{spec.manifest.deterministic}`",
        f"- **UI View:** `{spec.manifest.ui_view}`",
        "",
        "### Scientific Sources",
    ]
    for src in spec.manifest.scientific_sources:
        parts = [src.title]
        if src.year is not None:
            parts.append(f"({src.year})")
        if src.doi:
            parts.append(f"DOI: {src.doi}")
        if src.url:
            parts.append(src.url)
        citation_lines.append(f"- {' — '.join(parts)}")

    sections.append("\n".join(citation_lines))
    return "\n\n".join(sections) + "\n"


class ToolRegistry:
    """In-memory registry of discovered built-in tools and drop-in plugins."""

    def __init__(self) -> None:
        self._entries: dict[str, RegisteredTool] = {}
        self._by_cli: dict[str, str] = {}
        self.discovery_errors: dict[Path, str] = {}

    def register(
        self,
        spec: ActionSpec[Any, Any, Any],
        *,
        source: ToolSourceKind = "builtin",
        tool_dir: Path | None = None,
    ) -> None:
        """Register an `ActionSpec` by its `manifest.id` and `manifest.cli_name`."""
        tool_id = spec.manifest.id
        cli_name = spec.manifest.cli_name
        existing_cli_owner = self._by_cli.get(cli_name)
        if existing_cli_owner is not None and existing_cli_owner != tool_id:
            raise ToolContractError(
                f"CLI command `{cli_name}` already registered by `{existing_cli_owner}`."
            )
        self._entries[tool_id] = RegisteredTool(spec=spec, source=source, tool_dir=tool_dir)
        self._by_cli[cli_name] = tool_id

    def has(self, tool_id: str) -> bool:
        """Return True if `tool_id` is registered."""
        return tool_id in self._entries

    def get_entry(self, tool_id: str) -> RegisteredTool:
        """Return the `RegisteredTool` entry for `tool_id`."""
        entry = self._entries.get(tool_id)
        if entry is None:
            raise ToolNotFoundError(f"Unknown tool: `{tool_id}`")
        return entry

    def get(self, tool_id: str) -> ActionSpec[Any, Any, Any]:
        """Return the `ActionSpec` for `tool_id`."""
        return self.get_entry(tool_id).spec

    def get_by_cli_name(self, cli_name: str) -> ActionSpec[Any, Any, Any]:
        """Look up an `ActionSpec` by its CLI subcommand name (or tool ID)."""
        if cli_name in self._by_cli:
            return self._entries[self._by_cli[cli_name]].spec
        if cli_name in self._entries:
            return self._entries[cli_name].spec
        raise ToolNotFoundError(f"Unknown tool or CLI command: `{cli_name}`")

    def list_entries(self) -> list[RegisteredTool]:
        """Return all registered entries sorted deterministically by `tool_id`."""
        return [self._entries[key] for key in sorted(self._entries)]

    def list_tools(self) -> list[ActionSpec[Any, Any, Any]]:
        """Return all registered `ActionSpec` objects sorted by `tool_id`."""
        return [entry.spec for entry in self.list_entries()]

    def list_plugins(self) -> list[ActionSpec[Any, Any, Any]]:
        """Return registered plugin `ActionSpec` objects sorted by `tool_id`."""
        return [entry.spec for entry in self.list_entries() if entry.source == "plugin"]

    def tool_dir(self, tool_id: str) -> Path | None:
        """Return the source directory path for `tool_id`, if discovered from disk."""
        return self.get_entry(tool_id).tool_dir

    def is_plugin(self, tool_id: str) -> bool:
        """Return True when `tool_id` was loaded as an external/drop-in plugin."""
        return self.get_entry(tool_id).source == "plugin"

    def read_docs(self, tool_id: str) -> str:
        """Return formatted `README.md` + `manifest.toml` citations for `tool_id`."""
        entry = self.get_entry(tool_id)
        return format_tool_docs(entry.spec, tool_dir=entry.tool_dir)

    def check_contracts(self) -> dict[str, list[str]]:
        """Validate 5-file contracts across all discovered directories and surface errors."""
        results: dict[str, list[str]] = {}
        for entry in self.list_entries():
            if entry.tool_dir is not None:
                errs = validate_tool_dir(entry.tool_dir)
                if errs:
                    results[entry.spec.manifest.id] = errs
        for bad_dir, err in sorted(self.discovery_errors.items(), key=lambda kv: str(kv[0])):
            results[str(bad_dir)] = [err]
        return results

    def _build_smoke_payload(self, tool_id: str, tmp_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
        """Build deterministic offline smoke `(input_dict, settings_dict)` for built-in tools."""
        from nuklain.model.intervals import reverse_complement
        from nuklain.model.sequence import Feature, SequenceRecord

        # 240 bp synthetic plasmid containing EcoRI, BamHI, NGG PAM, and an intact ATG..TAA CDS
        core_orf = (
            "ATGGCTACCAAAGGTCTGGAACTGGAACTGTTCACTGGTGTTGTTCCGATTCTGGTGGAACTGGATGGCGAT"
            "GTGAACGGTCACAAATTCAGCGTGCGTGGCGAAGGTGAAGGTGATGCGACCAACGGCTAA"
        )  # 132 bp
        plasmid_seq = (
            "ATGCATGCTAGCTAGCTACGATCGGAATTCACCGGT"
            + core_orf
            + "GGATCCGCTAGCATCGATCGTAGCTAGCTAGCATGC"
            + "ACGATCGATCGTAGCTAGCTAGCATGCATGCATGCA"
        )
        dna_rec = SequenceRecord.from_sequence(
            plasmid_seq,
            id="pSelfTest",
            name="pSelfTest",
            topology="circular",
            features=[
                Feature(
                    id="cds_selftest",
                    label="cds_selftest",
                    type="CDS",
                    start=36,
                    end=36 + len(core_orf),
                    strand=1,
                )
            ],
        )

        if tool_id == "annotate":
            return {"record": dna_rec}, {}
        if tool_id == "codon_optimize":
            return {
                "record": dna_rec,
                "host_organism": "ecoli_k12",
                "avoid_enzymes": ["BsaI"],
            }, {}
        if tool_id == "campaign_run":
            vec_path = tmp_dir / "vec.fa"
            ins_path = tmp_dir / "ins.fa"
            out_dir = tmp_dir / "camp_out"
            vec_seq = (
                "GCTAGCATGCATGCTAGCTAGCATGCATGCTAGCTAGCATGC"
                "GAATTCACGTACGTACGTACGTACGTACGGATCC"
                "TGCAATGCATGCTAGCTAGCATGCATGCTAGCTAGCATGCAT"
            )
            vec_path.write_text(f">vec_1\n{vec_seq}\n", encoding="utf-8")
            ins_seq = "ATGGCACTGACCTCTCAGATGCTGCAGAACCAGTTCGCGTAA"
            ins_path.write_text(f">ins_1\n{ins_seq}\n", encoding="utf-8")
            return {
                "plan_data": {
                    "campaign_name": "selftest_campaign",
                    "workers": 1,
                    "inputs": {"backbone": str(vec_path), "inserts": str(ins_path)},
                    "backbone_prep": {"method": "digest", "enzymes": ["EcoRI", "BamHI"]},
                    "assembly": {"method": "gibson", "overlap_bp": 20},
                    "outputs": {"dir": str(out_dir), "formats": ["nkl"]},
                }
            }, {}
        if tool_id == "connectors":
            fx = tmp_dir / "ncbi_selftest.fa"
            fx.write_text(">NC_SELFTEST\nATGCGTACGTAGCTAGCTAGCATGCATG\n", encoding="utf-8")
            return {
                "action": "fetch",
                "provider": "ncbi",
                "accession": "NC_SELFTEST",
                "offline_fixture": fx,
            }, {}
        if tool_id == "convert":
            return {"record": dna_rec, "output_path": tmp_dir / "converted.fa"}, {}
        if tool_id == "crispr_design":
            return {"record": dna_rec}, {}
        if tool_id == "digest":
            return {"record": dna_rec, "enzymes": ["EcoRI", "BamHI"]}, {}
        if tool_id == "example_gc_window":
            return {"sequence": plasmid_seq}, {}
        if tool_id == "gibson":
            left_ov = plasmid_seq[:24]
            right_ov = plasmid_seq[120:144]
            f1 = right_ov + plasmid_seq[:80] + left_ov
            f2 = left_ov + plasmid_seq[80:144] + right_ov
            return {"sequences": [f1, f2]}, {}
        if tool_id == "golden_gate":
            p1 = "GACTGGTCTCAAATGCATGCTAGCTAGCATGCTAGGTAGAGACCAGTC"
            p2 = "GACTGGTCTCAAGGTTAGCTAGCTAGCATCGACAATGGGAGACCAGTC"
            return {"sequences": [p1, p2]}, {}
        if tool_id == "ligation":
            blunt = {"overhang_type": "blunt", "phosphorylated": True}
            return {
                "fragments": [
                    {
                        "id": "frag_a",
                        "sequence": "ATGCGTACGTAGCTAGCTAG",
                        "left_end": blunt,
                        "right_end": blunt,
                    },
                    {
                        "id": "frag_b",
                        "sequence": "GCTAGCTAGCATGCATGCAT",
                        "left_end": blunt,
                        "right_end": blunt,
                    },
                ]
            }, {}
        if tool_id == "logs":
            return {"action": "stats"}, {}
        if tool_id == "pcr":
            return {
                "record": dna_rec,
                "fwd_primer": plasmid_seq[36:56],
                "rev_primer": reverse_complement(plasmid_seq[140:160]),
            }, {}
        if tool_id == "primer_design":
            return {
                "record": dna_rec,
                "mode": "pair",
                "target_start": 40,
                "target_end": 140,
            }, {}
        if tool_id == "protein_props":
            return {"sequence": "MKVLPAGDTYFQWRHCSN"}, {}
        if tool_id == "render_figure":
            return {"record": dna_rec}, {}
        if tool_id == "seq_edit":
            return {
                "record": dna_rec,
                "operation": "insert",
                "position": 0,
                "sequence": "AAAA",
            }, {}
        if tool_id == "seq_inspect":
            return {"record": dna_rec, "action": "overview"}, {}
        if tool_id == "translate":
            return {"record": dna_rec, "mode": "frame"}, {}
        if tool_id == "ui_control":
            return {"action": "get_settings"}, {}
        if tool_id == "wizard_run":
            return {"action": "list"}, {}
        if tool_id == "workspace_ops":
            return {"action": "list_files"}, {}
        return {}, {}

    def self_test_tool(
        self,
        tool_id: str,
        *,
        workspace_root: Path | None = None,
    ) -> dict[str, Any]:
        """Run isolated contract, JSON-schema, and deterministic smoke checks for one tool."""
        from nuklain.registry.spec import ActionContext

        t0 = time.perf_counter()
        entry = self.get_entry(tool_id)
        spec = entry.spec
        errors: list[str] = []
        if entry.tool_dir is not None:
            errors.extend(validate_tool_dir(entry.tool_dir))

        try:
            default_settings = spec.settings_model()
            spec.input_model.model_json_schema()
            spec.settings_model.model_json_schema()
            spec.output_model.model_json_schema()
        except Exception as exc:
            errors.append(f"Schema validation failed: {type(exc).__name__}: {exc}")
            return {
                "tool_id": spec.manifest.id,
                "cli_name": spec.manifest.cli_name,
                "source": entry.source,
                "ok": False,
                "duration_ms": round((time.perf_counter() - t0) * 1000.0, 2),
                "errors": errors,
            }

        smoke_executed = False
        if not errors:
            try:
                with tempfile.TemporaryDirectory(prefix=f"nkl_selftest_{tool_id}_") as tmp:
                    tmp_path = Path(tmp)
                    ws_dir = workspace_root.resolve() if workspace_root is not None else tmp_path
                    if tool_id in {"workspace_ops", "convert", "campaign_run", "connectors"}:
                        ws_dir = tmp_path
                    raw_inp, raw_set = self._build_smoke_payload(tool_id, tmp_path)
                    required_fields = [
                        k for k, f in spec.input_model.model_fields.items() if f.is_required()
                    ]
                    if raw_inp or not required_fields:
                        inp_obj = spec.input_model.model_validate(raw_inp)
                        set_obj = (
                            spec.settings_model.model_validate(raw_set)
                            if raw_set
                            else default_settings
                        )
                        ctx = ActionContext(workspace_root=ws_dir, surface="python")
                        out_obj = spec.execute_fn(inp_obj, set_obj, ctx)
                        spec.output_model.model_validate(out_obj)
                        smoke_executed = True
            except Exception as exc:
                errors.append(f"Smoke execution failed: {type(exc).__name__}: {exc}")

        return {
            "tool_id": spec.manifest.id,
            "cli_name": spec.manifest.cli_name,
            "source": entry.source,
            "ok": len(errors) == 0,
            "smoke_executed": smoke_executed,
            "duration_ms": round((time.perf_counter() - t0) * 1000.0, 2),
            "errors": errors,
        }

    def self_test_all(self, *, workspace_root: Path | None = None) -> dict[str, Any]:
        """Run contract, schema, and smoke checks across every registered tool and plugin."""
        reports: list[dict[str, Any]] = []
        for entry in self.list_entries():
            reports.append(
                self.self_test_tool(entry.spec.manifest.id, workspace_root=workspace_root)
            )
        for bad_dir, err in sorted(self.discovery_errors.items(), key=lambda kv: str(kv[0])):
            reports.append(
                {
                    "tool_id": str(bad_dir),
                    "cli_name": "",
                    "source": "plugin",
                    "ok": False,
                    "smoke_executed": False,
                    "duration_ms": 0.0,
                    "errors": [err],
                }
            )
        passed = sum(1 for item in reports if item["ok"])
        failed = len(reports) - passed
        return {
            "ok": len(reports) > 0 and failed == 0,
            "total": len(reports),
            "passed": passed,
            "failed": failed,
            "tools": reports,
        }

    @classmethod
    def discover(
        cls,
        *,
        builtin_dir: Path | None = None,
        plugin_dirs: Sequence[Path] | None = None,
        repo_root: Path | None = None,
        strict: bool = False,
    ) -> ToolRegistry:
        """Auto-discover compliant tools in `tools/*/` and plugins in `plugins/*/`."""
        registry = cls()
        resolved_root = repo_root or _identity.find_repo_root()
        resolved_builtin = builtin_dir or (Path(__file__).resolve().parent.parent / "tools")

        search_roots: list[tuple[Path, ToolSourceKind]] = [(resolved_builtin, "builtin")]
        if plugin_dirs is not None:
            for pdir in plugin_dirs:
                search_roots.append((pdir, "plugin"))
        elif resolved_root is not None:
            search_roots.append((resolved_root / "plugins", "plugin"))
        else:
            bundled_plugins = resolve_bundled_plugins_dir()
            if bundled_plugins is not None:
                search_roots.append((bundled_plugins, "plugin"))

        for parent, source in search_roots:
            if not parent.is_dir():
                continue
            for item in sorted(parent.iterdir()):
                if not item.is_dir() or item.name.startswith((".", "_")):
                    continue
                if not (item / "manifest.toml").is_file():
                    continue
                try:
                    spec = load_spec_from_dir(item)
                    registry.register(spec, source=source, tool_dir=item.resolve())
                except Exception as exc:
                    if strict:
                        raise
                    registry.discovery_errors[item.resolve()] = str(exc)

        return registry


def get_default_registry(*, repo_root: Path | None = None) -> ToolRegistry:
    """Discover and return a fresh `ToolRegistry` for the current repository."""
    return ToolRegistry.discover(repo_root=repo_root)
