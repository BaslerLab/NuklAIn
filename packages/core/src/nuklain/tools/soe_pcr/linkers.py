"""Curated linker, protease site, epitope tag, and codon usage loader (`configs/features/linkers_tags.toml`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from nuklain.resources import resolve_config_file

_LINKERS_REL = Path("configs") / "features" / "linkers_tags.toml"


@dataclass(frozen=True)
class LinkerTagEntry:
    """In-frame peptide linker, protease cleavage site, or fusion tag entry."""

    id: str
    aliases: tuple[str, ...]
    label: str
    category: str
    dna_seq: str
    protein_seq: str
    length_bp: int
    recommended_position: str
    requires_linker: bool
    steric_notes: str


def _resolve_linkers_path(workspace_root: Path | None = None) -> Path:
    chosen = resolve_config_file(_LINKERS_REL, workspace_root=workspace_root)
    if chosen is None:
        raise FileNotFoundError(
            f"Could not locate `{_LINKERS_REL}` in workspace, repository, or bundled `_data`."
        )
    return chosen


def load_linkers_tags_catalog(workspace_root: Path | None = None) -> dict[str, LinkerTagEntry]:
    """Load curated linkers, protease sites, and tags keyed by canonical ID."""
    path = _resolve_linkers_path(workspace_root)
    raw = tomllib.loads(path.read_text(encoding="utf-8"))
    out: dict[str, LinkerTagEntry] = {}
    for sec in ("linkers", "protease_sites", "tags"):
        tbl = raw.get(sec, {})
        if not isinstance(tbl, dict):
            continue
        for key, item in tbl.items():
            if not isinstance(item, dict):
                continue
            eid = str(item.get("id") or key)
            aliases = tuple(str(a) for a in item.get("aliases", []) if str(a).strip())
            dna = "".join(str(item.get("dna_seq", "")).split()).upper()
            out[eid] = LinkerTagEntry(
                id=eid,
                aliases=aliases,
                label=str(item.get("label") or eid),
                category=str(item.get("category") or sec),
                dna_seq=dna,
                protein_seq=str(item.get("protein_seq") or ""),
                length_bp=int(item.get("length_bp") or len(dna)),
                recommended_position=str(item.get("recommended_position") or "internal"),
                requires_linker=bool(item.get("requires_linker", False)),
                steric_notes=str(item.get("steric_notes") or ""),
            )
    return out


def resolve_linker_or_tag(name: str, workspace_root: Path | None = None) -> LinkerTagEntry:
    """Resolve a linker, protease site, or tag by ID or alias (case-insensitive)."""
    catalog = load_linkers_tags_catalog(workspace_root=workspace_root)
    cleaned = name.strip()
    if cleaned in catalog:
        return catalog[cleaned]
    low = cleaned.lower()
    for entry in catalog.values():
        if entry.id.lower() == low or any(a.lower() == low for a in entry.aliases):
            return entry
    available = ", ".join(sorted(catalog))
    raise KeyError(f"Unknown linker/protease/tag `{name}` in linkers_tags.toml. Available: {available}.")


def load_codon_usage_table(
    organism: str = "ecoli",
    *,
    workspace_root: Path | None = None,
) -> dict[str, float]:
    """Load relative synonymous codon adaptiveness weights (`AAA` -> float) from `linkers_tags.toml`."""
    path = _resolve_linkers_path(workspace_root)
    raw: dict[str, Any] = tomllib.loads(path.read_text(encoding="utf-8"))
    tables = raw.get("codon_usage", {})
    if not isinstance(tables, dict) or not tables:
        raise ValueError("`[codon_usage]` table missing from configs/features/linkers_tags.toml.")
    key = organism.strip().lower()
    chosen: Any = None
    for k, v in tables.items():
        if str(k).lower() == key:
            chosen = v
            break
    if not isinstance(chosen, dict):
        available = ", ".join(sorted(str(k) for k in tables))
        raise KeyError(f"Unknown codon usage table `{organism}`. Available: {available}.")
    return {str(c).upper(): float(w) for c, w in chosen.items()}
