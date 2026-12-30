"""Anonymous round-trip verification against optional external `Examples/` datasets.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest
from nuklain.io import default_extension, detect_format, load_sequence, save_sequence

_REPO_ROOT = Path(__file__).resolve().parents[2]
_EXAMPLES_DIR = _REPO_ROOT / "Examples"
_TOPOLOGY_PRESERVING_FORMATS = frozenset(
    {"nkl", "nkl.gz", "snapgene", "genbank", "embl", "gff3", "opencloning", "tsv", "csv"}
)
_SUPPORTED_REEXPORT_FORMATS = frozenset(
    {"nkl", "nkl.gz", "snapgene", "genbank", "embl", "gff3", "opencloning", "fasta", "tsv", "csv"}
)


def test_examples_anonymous_round_trip(tmp_path: Path) -> None:
    """Anonymously load every file in `Examples/` and round-trip via `.nkl` and source format.

    Confidentiality invariant: no filename, stem, sequence, length, feature label,
    or origin software is ever printed, logged, or persisted in temp filenames or messages.
    """
    if not _EXAMPLES_DIR.is_dir():
        pytest.skip("Optional Examples/ directory is not present in this checkout.")

    entry_names = sorted(os.listdir(_EXAMPLES_DIR))
    tested_count = 0

    for idx in range(len(entry_names)):
        candidate = _EXAMPLES_DIR / entry_names[idx]
        if not candidate.is_file() or entry_names[idx].startswith("."):
            continue

        tested_count += 1
        try:
            src_fmt = detect_format(candidate)
        except Exception as exc:
            pytest.fail(
                f"Example index {idx} failed format detection ({type(exc).__name__}).",
                pytrace=False,
            )

        try:
            record = load_sequence(candidate, format=src_fmt)
        except Exception as exc:
            pytest.fail(
                f"Example index {idx} failed load_sequence ({type(exc).__name__}).",
                pytrace=False,
            )

        nkl_tmp = tmp_path / f"anon_{idx}.nkl"
        try:
            save_sequence(record, nkl_tmp, format="nkl")
            nkl_reloaded = load_sequence(nkl_tmp, format="nkl")
        except Exception as exc:
            pytest.fail(
                f"Example index {idx} failed .nkl round-trip ({type(exc).__name__}).",
                pytrace=False,
            )

        nkl_seq_ok = nkl_reloaded.sequence_str() == record.sequence_str()
        nkl_len_ok = nkl_reloaded.current.length == record.current.length
        nkl_topo_ok = nkl_reloaded.topology == record.topology
        nkl_sha_ok = nkl_reloaded.current.sha256 == record.current.sha256
        assert nkl_seq_ok, f"Example index {idx}: .nkl round-trip sequence mismatch."
        assert nkl_len_ok, f"Example index {idx}: .nkl round-trip length mismatch."
        assert nkl_topo_ok, f"Example index {idx}: .nkl round-trip topology mismatch."
        assert nkl_sha_ok, f"Example index {idx}: .nkl round-trip sha256 mismatch."

        if src_fmt in _SUPPORTED_REEXPORT_FORMATS:
            rt_ext = default_extension(
                src_fmt,
                molecule=record.molecule,
                gzip=(src_fmt == "nkl.gz"),
            )
            rt_tmp = tmp_path / f"anon_{idx}_src{rt_ext}"
            try:
                save_sequence(record, rt_tmp, format=src_fmt)
                rt_reloaded = load_sequence(rt_tmp, format=src_fmt)
            except Exception as exc:
                pytest.fail(
                    f"Example index {idx} failed source-format round-trip ({type(exc).__name__}).",
                    pytrace=False,
                )

            rt_seq_ok = rt_reloaded.sequence_str() == record.sequence_str()
            rt_len_ok = rt_reloaded.current.length == record.current.length
            assert rt_seq_ok, f"Example index {idx}: source-format round-trip sequence mismatch."
            assert rt_len_ok, f"Example index {idx}: source-format round-trip length mismatch."
            if src_fmt in _TOPOLOGY_PRESERVING_FORMATS:
                rt_topo_ok = rt_reloaded.topology == record.topology
                assert rt_topo_ok, f"Example index {idx}: source-format topology mismatch."

        # Clean up temp artifacts per entry to keep disk minimal
        nkl_tmp.unlink(missing_ok=True)
        if src_fmt in _SUPPORTED_REEXPORT_FORMATS:
            rt_tmp.unlink(missing_ok=True)

    if tested_count == 0:
        pytest.skip("Optional Examples/ directory contains no sequence files.")
