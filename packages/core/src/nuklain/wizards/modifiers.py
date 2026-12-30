"""Declarative CDS sequence modifiers and extensible hook registry for scalable cloning.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from collections.abc import Callable
from typing import Any, overload

from pydantic import BaseModel, ConfigDict, Field, field_validator

from nuklain.model.sequence import Feature

_IUPAC_DNA_RE = re.compile(r"^[ACGTRYKMSWBDHVN]+$")
_ALT_BACTERIAL_STARTS = frozenset({"GTG", "TTG", "CTG"})
_ALL_START_CODONS = frozenset({"ATG", "GTG", "TTG", "CTG"})
_STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})

CdsModifierHookResult = tuple[str, list[str] | str | None]
CdsModifierHook = Callable[[str, Feature, "CdsModifierConfig"], CdsModifierHookResult]

_HOOK_REGISTRY: dict[str, CdsModifierHook] = {}


def _normalize_optional_dna(raw: str, field_name: str) -> str:
    cleaned = re.sub(r"\s+", "", raw).upper().replace("U", "T")
    if not cleaned:
        return ""
    if not _IUPAC_DNA_RE.match(cleaned):
        raise ValueError(f"'{field_name}' contains non-IUPAC DNA characters: {cleaned[:40]}")
    return cleaned


class CdsModifierConfig(BaseModel):
    """Declarative configuration controlling CDS preprocessing prior to cloning."""

    model_config = ConfigDict(extra="forbid")

    keep_native: bool = True
    normalize_alt_start_to_atg: bool = False
    strip_start_codon: bool = False
    strip_stop_codon: bool = False
    n_terminal_trim_codons: int = Field(default=0, ge=0)
    five_prime_adapter: str = ""
    three_prime_adapter: str = ""
    extra_hooks: list[str] = Field(default_factory=list)

    @field_validator("five_prime_adapter", "three_prime_adapter", mode="before")
    @classmethod
    def _clean_adapter(cls, value: Any) -> str:
        if value is None:
            return ""
        return _normalize_optional_dna(str(value), "adapter")


@overload
def register_cds_modifier_hook(name: str, hook: CdsModifierHook) -> CdsModifierHook: ...


@overload
def register_cds_modifier_hook(
    name: str, hook: None = None
) -> Callable[[CdsModifierHook], CdsModifierHook]: ...


def register_cds_modifier_hook(
    name: str,
    hook: CdsModifierHook | None = None,
) -> CdsModifierHook | Callable[[CdsModifierHook], CdsModifierHook]:
    """Register a named CDS modifier hook (supports direct call or decorator usage)."""
    cleaned = name.strip()
    if not cleaned:
        raise ValueError("CDS modifier hook name cannot be empty.")

    def _register(fn: CdsModifierHook) -> CdsModifierHook:
        if not callable(fn):
            raise TypeError(f"CDS modifier hook '{cleaned}' must be callable.")
        _HOOK_REGISTRY[cleaned] = fn
        return fn

    if hook is not None:
        return _register(hook)
    return _register


def unregister_cds_modifier_hook(name: str) -> bool:
    """Remove a registered hook by name, returning True if it was present."""
    return _HOOK_REGISTRY.pop(name.strip(), None) is not None


def get_cds_modifier_hook(name: str) -> CdsModifierHook | None:
    """Look up a registered CDS modifier hook by name."""
    return _HOOK_REGISTRY.get(name.strip())


def list_cds_modifier_hooks() -> list[str]:
    """Return sorted names of currently registered CDS modifier hooks."""
    return sorted(_HOOK_REGISTRY)


def apply_cds_modifiers(
    cds_dna: str,
    feature: Feature,
    cfg: CdsModifierConfig,
) -> tuple[str, list[str]]:
    """Apply declarative CDS sequence modifiers and registered hooks deterministically.

    Returns ``(modified_cds_dna, human_readable_notes)``. With default
    ``CdsModifierConfig()``, the input CDS is returned unchanged with no notes.
    """
    seq = _normalize_optional_dna(cds_dna, "cds_dna")
    if not seq:
        raise ValueError(f"CDS '{feature.label or feature.id}' sequence cannot be empty.")

    notes: list[str] = []
    feat_label = feature.label or feature.id or "CDS"

    if cfg.normalize_alt_start_to_atg and not cfg.strip_start_codon:
        if len(seq) >= 3 and len(seq) % 3 == 0:
            first_codon = seq[:3]
            if first_codon in _ALT_BACTERIAL_STARTS:
                seq = "ATG" + seq[3:]
                notes.append(
                    f"Normalized alternative start codon {first_codon}->ATG for '{feat_label}'."
                )
        else:
            notes.append(
                f"Skipped start normalization for '{feat_label}': length {len(seq)} bp is not codon-aligned."
            )

    if cfg.strip_start_codon:
        if len(seq) >= 6 and len(seq) % 3 == 0 and seq[:3] in _ALL_START_CODONS:
            orig_start = seq[:3]
            seq = seq[3:]
            notes.append(f"Stripped initiation codon '{orig_start}' from '{feat_label}'.")
        elif len(seq) < 6:
            notes.append(f"Skipped start codon stripping for '{feat_label}': sequence too short.")

    if cfg.n_terminal_trim_codons > 0:
        trim_bp = cfg.n_terminal_trim_codons * 3
        if trim_bp >= len(seq):
            raise ValueError(
                f"n_terminal_trim_codons={cfg.n_terminal_trim_codons} ({trim_bp} bp) "
                f"exceeds CDS '{feat_label}' length ({len(seq)} bp)."
            )
        seq = seq[trim_bp:]
        notes.append(
            f"Trimmed {cfg.n_terminal_trim_codons} N-terminal codon(s) ({trim_bp} bp) from '{feat_label}'."
        )

    if cfg.strip_stop_codon:
        if len(seq) >= 6 and len(seq) % 3 == 0 and seq[-3:] in _STOP_CODONS:
            orig_stop = seq[-3:]
            seq = seq[:-3]
            notes.append(f"Stripped terminal stop codon '{orig_stop}' from '{feat_label}'.")

    for hook_name in cfg.extra_hooks:
        hook_fn = _HOOK_REGISTRY.get(hook_name.strip())
        if hook_fn is None:
            raise ValueError(f"Unknown CDS modifier hook '{hook_name}'.")
        updated_seq, hook_notes = hook_fn(seq, feature, cfg)
        seq = _normalize_optional_dna(updated_seq, f"hook[{hook_name}]")
        if not seq:
            raise ValueError(f"CDS modifier hook '{hook_name}' produced an empty sequence.")
        if isinstance(hook_notes, str):
            if hook_notes.strip():
                notes.append(hook_notes.strip())
        elif hook_notes is not None:
            notes.extend(str(n).strip() for n in hook_notes if str(n).strip())

    five_adapter = _normalize_optional_dna(cfg.five_prime_adapter, "five_prime_adapter")
    if five_adapter:
        seq = five_adapter + seq
        notes.append(f"Prepended 5' adapter ({len(five_adapter)} bp: {five_adapter}).")

    three_adapter = _normalize_optional_dna(cfg.three_prime_adapter, "three_prime_adapter")
    if three_adapter:
        seq = seq + three_adapter
        notes.append(f"Appended 3' adapter ({len(three_adapter)} bp: {three_adapter}).")

    return seq, notes


__all__ = [
    "CdsModifierConfig",
    "CdsModifierHook",
    "CdsModifierHookResult",
    "apply_cds_modifiers",
    "get_cds_modifier_hook",
    "list_cds_modifier_hooks",
    "register_cds_modifier_hook",
    "unregister_cds_modifier_hook",
]
