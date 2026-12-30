"""Pure deterministic sliding-window GC fraction plugin implementation.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib
from pathlib import Path

from nuklain.io.nkl_json import load_nkl
from nuklain.model.intervals import Topology
from nuklain.registry.loader import load_manifest
from nuklain.registry.spec import ActionContext, ActionSpec

from .schema import GcWindowInput, GcWindowOutput, GcWindowPoint, GcWindowSettings

_PLUGIN_DIR = Path(__file__).resolve().parent


def _load_sequence_from_file(path: Path) -> tuple[str, Topology]:
    """Load sequence text and topology via `io.dispatch` or built-in `.nkl`/FASTA fallback."""
    try:
        dispatch_mod = importlib.import_module("nuklain.io.dispatch")
        loader = getattr(dispatch_mod, "load_sequence", None)
        if callable(loader):
            rec = loader(path)
            return str(rec.sequence_str()), rec.topology
    except ImportError:
        pass

    lower = path.name.lower()
    if lower.endswith((".nkl", ".nkl.gz")):
        rec = load_nkl(path)
        return rec.sequence_str(), rec.topology

    # Minimal FASTA fallback when `io.dispatch` is not yet present.
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith(">")
    ]
    return "".join(lines).upper(), "linear"


def _gc_fraction(subseq: str, precision: int) -> float:
    gc = subseq.count("G") + subseq.count("C")
    return round(gc / len(subseq), precision)


def execute(inp: GcWindowInput, settings: GcWindowSettings, ctx: ActionContext) -> GcWindowOutput:
    """Compute deterministic sliding-window GC fraction across linear or circular sequences."""
    _ = ctx
    if inp.sequence is not None:
        clean_seq = "".join(inp.sequence.split()).upper()
        topology: Topology = inp.topology or ("circular" if settings.circular else "linear")
    else:
        assert inp.input_file is not None
        loaded_seq, file_topology = _load_sequence_from_file(inp.input_file)
        clean_seq = "".join(loaded_seq.split()).upper()
        topology = inp.topology or ("circular" if settings.circular else file_topology)

    seq_len = len(clean_seq)
    if seq_len == 0:
        raise ValueError("Input sequence is empty.")
    if settings.window_size > seq_len:
        raise ValueError(
            f"`window_size` ({settings.window_size}) exceeds sequence length ({seq_len})."
        )

    windows: list[GcWindowPoint] = []
    if topology == "circular":
        doubled = clean_seq + clean_seq
        for start in range(0, seq_len, settings.step):
            subseq = doubled[start : start + settings.window_size]
            raw_end = start + settings.window_size
            end = seq_len if raw_end == seq_len else raw_end % seq_len
            windows.append(
                GcWindowPoint(
                    start=start,
                    end=end,
                    gc_fraction=_gc_fraction(subseq, settings.precision),
                )
            )
    else:
        for start in range(0, seq_len - settings.window_size + 1, settings.step):
            end = start + settings.window_size
            subseq = clean_seq[start:end]
            windows.append(
                GcWindowPoint(
                    start=start,
                    end=end,
                    gc_fraction=_gc_fraction(subseq, settings.precision),
                )
            )

    gc_values = [w.gc_fraction for w in windows]
    overall_gc = _gc_fraction(clean_seq, settings.precision)
    return GcWindowOutput(
        sequence_length=seq_len,
        topology=topology,
        overall_gc=overall_gc,
        window_count=len(windows),
        min_gc=min(gc_values),
        max_gc=max(gc_values),
        windows=windows,
    )


SPEC: ActionSpec[GcWindowInput, GcWindowSettings, GcWindowOutput] = ActionSpec(
    manifest=load_manifest(_PLUGIN_DIR / "manifest.toml"),
    input_model=GcWindowInput,
    settings_model=GcWindowSettings,
    output_model=GcWindowOutput,
    execute_fn=execute,
    readme_path=_PLUGIN_DIR / "README.md",
)
