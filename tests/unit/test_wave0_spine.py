"""Wave 0 contract spine tests for identity, circular intervals, models, config, and redaction.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

import pytest
from nuklain.config import ConfigResolver
from nuklain.identity import ATTRIBUTION, find_repo_root, load_identity
from nuklain.model import CircularInterval, SequenceRecord, reverse_complement
from nuklain.registry import BaseToolSettings
from nuklain.storage import redact_secrets


class _SampleSettings(BaseToolSettings):
    target_tm: float = 60.0
    enzyme: str = "BsaI"


def test_identity_tokens_match_locked_spec() -> None:
    """Identity tokens match locked NuklAIn / Fred / Pixi / MIT decisions."""
    root = find_repo_root()
    assert root is not None
    identity = load_identity(root)
    assert identity.PROJECT_NAME == "NuklAIn"
    assert identity.AGENT_NAME == "Fred"
    assert identity.PY_PACKAGE == "nuklain"
    assert identity.CLI_BIN == "nkl"
    assert identity.SEQ_EXT == ".nkl"
    assert identity.PLAN_EXT == ".nklplan.toml"
    assert identity.WORKSPACE_DIR == ".nuklain"
    assert identity.LICENSE == "MIT"
    assert identity.ATTRIBUTION == ATTRIBUTION


def test_circular_interval_wrap_rotation_and_flip() -> None:
    """Origin-spanning circular intervals preserve sequence slices across rotation and flip."""
    seq = "AAACCCGGGTTT"  # len = 12
    iv = CircularInterval(start=9, end=3, strand=1)
    assert iv.spans_origin() is True
    assert iv.length(len(seq), "circular") == 6
    assert iv.contains(10, len(seq), "circular") is True
    assert iv.contains(1, len(seq), "circular") is True
    assert iv.contains(5, len(seq), "circular") is False
    assert iv.extract(seq, "circular") == "TTTAAA"

    with pytest.raises(ValueError):
        iv.length(len(seq), "linear")

    offset = 4
    rotated_seq = seq[offset:] + seq[:offset]
    rotated_iv = iv.rotate(offset, len(seq))
    assert rotated_iv.extract(rotated_seq, "circular") == "TTTAAA"

    rc_seq = reverse_complement(seq, "DNA")
    flipped_iv = iv.flip(len(seq), "circular")
    assert flipped_iv.strand == -1
    assert flipped_iv.extract(rc_seq, "circular", orient_by_strand=True) == "TTTAAA"


def test_sequence_record_construction_and_chunking() -> None:
    """SequenceRecord normalizes sequence, chunks at 80 cols, and aliases `schema`."""
    seq = "atgc" * 25  # 100 bp
    rec = SequenceRecord.from_sequence(seq, id="pTest", topology="circular")
    assert rec.schema_version == "nkl/1.0"
    assert rec.current.length == 100
    assert [len(chunk) for chunk in rec.current.seq] == [80, 20]
    assert rec.sequence_str() == seq.upper()
    dumped = rec.model_dump(by_alias=True)
    assert dumped["schema"] == "nkl/1.0"


def test_config_resolver_four_layer_precedence_and_hash(tmp_path: Path) -> None:
    """Settings merge cleanly in order Defaults < Workspace < File < Overrides."""
    settings_toml = tmp_path / "override.toml"
    settings_toml.write_text('target_tm = 63.5\nenzyme = "BsmBI"\n', encoding="utf-8")

    model, effective, sha = ConfigResolver.resolve(
        _SampleSettings,
        workspace_config={"target_tm": 61.0, "seed": 7},
        settings_file=settings_toml,
        overrides={"target_tm": 65.0, "enzyme": None},
    )
    assert model.target_tm == 65.0
    assert model.enzyme == "BsmBI"
    assert model.seed == 7
    assert effective["target_tm"] == 65.0

    _, _, sha2 = ConfigResolver.resolve(
        _SampleSettings,
        workspace_config={"target_tm": 61.0, "seed": 7},
        settings_file=settings_toml,
        overrides={"target_tm": 65.0},
    )
    assert sha == sha2


def test_redact_secrets_masks_nested_keys() -> None:
    """Sensitive fields are stripped recursively prior to log persistence."""
    payload = {
        "api_key": "sk-secret",
        "headers": {"Authorization": "Bearer abc", "X-Other": "safe"},
        "steps": [{"access_token": "tok123"}],
    }
    redacted = redact_secrets(payload)
    assert redacted["api_key"] == "***REDACTED***"
    assert redacted["headers"]["Authorization"] == "***REDACTED***"
    assert redacted["headers"]["X-Other"] == "safe"
    assert redacted["steps"][0]["access_token"] == "***REDACTED***"
