"""Unit and Hypothesis property tests for circular/linear `seq_edit` operations.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import settings as hyp_settings
from hypothesis import strategies as st

from nuklain.config import ConfigResolver
from nuklain.history.dag import checkout_state
from nuklain.io import load_sequence
from nuklain.model import Feature, Primer, SequenceRecord, reverse_complement
from nuklain.registry.spec import ActionContext
from nuklain.tools.seq_edit.schema import InputModel, SettingsModel
from nuklain.tools.seq_edit.tool import SPEC, execute

_ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)
_HTML_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")


def _ctx(workspace: Path) -> ActionContext:
    return ActionContext(workspace_root=workspace, surface="cli")


def _sample_plasmid() -> SequenceRecord:
    # 100 bp synthetic circular plasmid with regular and origin-spanning features + primers
    seq = (
        "ATGCGTAAGCTTGACGTCAATGCCGGATCCTAGCGTAACC"  # 0..40
        "TTGGCATTAGCAACGTAGTCGTCAGCTAGTCGAATTCCAT"  # 40..80
        "GCTAGACGTTGCAAGGTTAC"                      # 80..100
    )
    return SequenceRecord.from_sequence(
        seq,
        id="syn_p01",
        name="syn_p01",
        topology="circular",
        features=[
            Feature(id="f_prom", start=10, end=25, strand=1, type="promoter", label="Psyn"),
            Feature(id="f_cds", start=30, end=75, strand=1, type="CDS", label="synCDS"),
            Feature(id="f_wrap", start=90, end=12, strand=1, type="misc_feature", label="OriSpan"),
            Feature(id="f_rev_wrap", start=85, end=6, strand=-1, type="terminator", label="RevWrap"),
        ],
        primers=[
            Primer(id="p1", name="fwd", sequence=seq[10:30], start=10, end=30, strand=1),
        ],
    )


def test_seq_edit_manifest_docs_and_config_precedence(tmp_path: Path) -> None:
    """Verify ActionSpec, cli_name='edit', 4-section README/HTML, and ConfigResolver layers."""
    assert SPEC.manifest.id == "seq_edit"
    assert SPEC.manifest.cli_name == "edit"
    assert len(SPEC.manifest.scientific_sources) >= 1

    readme = SPEC.readme_path
    assert readme is not None
    assert readme.exists()
    html = readme.with_suffix(".html")
    assert html.exists()
    text = readme.read_text(encoding="utf-8")
    assert _ATTRIBUTION in text
    raw_html = html.read_text(encoding="utf-8")
    plain_html = _SPACE_RE.sub(" ", _HTML_TAG_RE.sub("", raw_html)).replace("( ", "(").replace(" )", ")")
    assert _ATTRIBUTION in raw_html or _ATTRIBUTION in plain_html
    headings = [line.strip().lower() for line in text.splitlines() if line.startswith("#")]
    assert any(re.search(r"overview|purpose|scope", h) for h in headings)
    assert any("scientific" in h for h in headings)
    assert any("settings" in h for h in headings)
    assert any("example" in h for h in headings)

    sf = tmp_path / "edit_settings.json"
    sf.write_text(json.dumps({"preserve_features": False, "shift_reading_frames": True}), encoding="utf-8")
    ws_cfg = {"branch_on_restore": False}
    resolved, _, _ = ConfigResolver.resolve(
        SettingsModel,
        workspace_config=ws_cfg,
        settings_file=sf,
        overrides={"preserve_features": True},
    )
    assert resolved.preserve_features is True
    assert resolved.branch_on_restore is False
    assert resolved.shift_reading_frames is True


def test_seq_edit_circular_slice_and_set_origin(tmp_path: Path) -> None:
    """Verify circular origin-spanning slice (+1/-1) and set_origin rotation invariance."""
    rec = _sample_plasmid()
    seq = rec.sequence_str()

    # Origin-spanning slice [90, 12) captures tail 10bp + head 12bp = 22bp linear fragment
    res_slice = execute(
        InputModel(record=rec, operation="slice", start=90, end=12, strand=1),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert res_slice.record.topology == "linear"
    assert res_slice.record.sequence_str() == seq[90:] + seq[:12]
    assert any(f.label == "OriSpan" and f.start == 0 and f.end == 22 for f in res_slice.record.current.features)

    # Reverse-complement origin-spanning slice
    res_rc_slice = execute(
        InputModel(record=rec, operation="slice", start=85, end=6, strand=-1),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert res_rc_slice.record.sequence_str() == reverse_complement(seq[85:] + seq[:6], "DNA")

    # Circular set_origin rotates sequence and shifts circular coordinates without corrupting extracted DNA
    res_rot = execute(
        InputModel(record=rec, operation="set_origin", position=20),
        SettingsModel(),
        _ctx(tmp_path),
    )
    rot_seq = res_rot.record.sequence_str()
    assert rot_seq == seq[20:] + seq[:20]
    for orig_feat in rec.current.features:
        new_feat = next(f for f in res_rot.record.current.features if f.id == orig_feat.id)
        assert new_feat.to_interval().extract(
            rot_seq, "circular", molecule="DNA"
        ) == orig_feat.to_interval().extract(seq, "circular", molecule="DNA")


def test_seq_edit_insert_delete_replace_and_frameshift_warnings(tmp_path: Path) -> None:
    """Verify insert, delete, replace coordinate shifts, origin-wrap deletion, and CDS frameshift warnings."""
    rec = _sample_plasmid()
    orig_seq = rec.sequence_str()

    # Insert 3 bp inside synCDS [30, 75) -> no frameshift warning
    in_frame = execute(
        InputModel(record=rec, operation="insert", position=45, sequence="ATG"),
        SettingsModel(shift_reading_frames=True),
        _ctx(tmp_path),
    )
    assert in_frame.record.current.length == 103
    assert in_frame.warnings == []
    cds_in = next(f for f in in_frame.record.current.features if f.id == "f_cds")
    assert (cds_in.start, cds_in.end) == (30, 78)
    wrap_in = next(f for f in in_frame.record.current.features if f.id == "f_wrap")
    assert (wrap_in.start, wrap_in.end) == (93, 12)

    # Insert 2 bp inside synCDS [30, 75) -> frameshift warning emitted
    frameshift = execute(
        InputModel(record=rec, operation="insert", position=45, sequence="AA"),
        SettingsModel(shift_reading_frames=True),
        _ctx(tmp_path),
    )
    assert len(frameshift.warnings) == 1
    assert "synCDS" in frameshift.warnings[0]

    # Delete 3 bp inside synCDS [33, 36)
    deleted = execute(
        InputModel(record=rec, operation="delete", start=33, end=36),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert deleted.record.current.length == 97
    assert deleted.record.sequence_str() == orig_seq[:33] + orig_seq[36:]

    # Circular origin-spanning delete [95, 5) trims tail 5bp + head 5bp -> 90 bp
    wrap_del = execute(
        InputModel(record=rec, operation="delete", start=95, end=5),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert wrap_del.record.current.length == 90
    assert wrap_del.record.sequence_str() == orig_seq[5:95]

    # Replace [10, 25) with 4 bp motif
    replaced = execute(
        InputModel(record=rec, operation="replace", start=10, end=25, sequence="GGGG"),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert replaced.record.sequence_str() == orig_seq[:10] + "GGGG" + orig_seq[25:]
    assert replaced.record.current.length == 89


def test_seq_edit_revcomp_annotate_history_restore_and_diff(tmp_path: Path) -> None:
    """Verify full/sub-interval revcomp, annotate CRUD, history_restore branching, and history_diff."""
    rec = _sample_plasmid()
    orig_seq = rec.sequence_str()

    # Full-sequence revcomp flips coordinates and strands across origin
    rc_full = execute(InputModel(record=rec, operation="revcomp"), SettingsModel(), _ctx(tmp_path))
    assert rc_full.record.sequence_str() == reverse_complement(orig_seq, "DNA")
    for orig_feat in rec.current.features:
        flipped = next(f for f in rc_full.record.current.features if f.id == orig_feat.id)
        assert flipped.strand == -orig_feat.strand

    # Sub-interval revcomp [10, 25) flips Psyn inside it without altering surrounding sequence
    rc_sub = execute(
        InputModel(record=rec, operation="revcomp", start=10, end=25),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert rc_sub.record.sequence_str() == orig_seq[:10] + reverse_complement(orig_seq[10:25], "DNA") + orig_seq[25:]
    prom_flipped = next(f for f in rc_sub.record.current.features if f.id == "f_prom")
    assert prom_flipped.strand == -1

    # Annotate add -> update -> remove chain + save_sequence to .nkl
    out_file = tmp_path / "edited.nkl"
    step1 = execute(
        InputModel(
            record=rec,
            operation="annotate",
            annotate_action="add",
            feature_id="f_tag",
            start=92,
            end=8,
            strand=1,
            feature_type="misc_feature",
            feature_label="AddedTag",
            feature_color="#a6e3a1",
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    op1 = step1.head_op
    assert op1 is not None

    step2 = execute(
        InputModel(
            record=step1.record,
            operation="insert",
            position=50,
            sequence="CCC",
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    op2 = step2.head_op
    assert op2 is not None and op2 != op1

    step3 = execute(
        InputModel(
            record=step2.record,
            operation="annotate",
            annotate_action="update",
            feature_id="f_tag",
            feature_label="UpdatedTag",
            feature_color="#f38ba8",
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert any(f.label == "UpdatedTag" for f in step3.record.current.features)

    # history_diff between op1 and head
    diff_res = execute(
        InputModel(record=step3.record, operation="history_diff", from_op_id=op1),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert diff_res.diff is not None
    assert diff_res.diff["length_before"] == 100
    assert diff_res.diff["length_after"] == 103
    assert diff_res.diff["length_delta"] == 3
    assert diff_res.diff["sequence_changed"] is True

    # Branching history_restore back to op1 appends a merge node
    restored_branch = execute(
        InputModel(record=step3.record, operation="history_restore", target_op_id=op1, output_path=out_file),
        SettingsModel(branch_on_restore=True),
        _ctx(tmp_path),
    )
    assert restored_branch.record.current.length == 100
    assert len(restored_branch.record.history) == len(step3.record.history) + 1
    assert restored_branch.output_path == out_file
    assert load_sequence(out_file).head_op == restored_branch.head_op

    # Non-branching restore rewinds directly to root
    restored_root = execute(
        InputModel(record=step3.record, operation="history_restore", target_op_id="__root__"),
        SettingsModel(branch_on_restore=False),
        _ctx(tmp_path),
    )
    assert restored_root.record.sequence_str() == orig_seq
    assert restored_root.record.head_op is None

    # Annotate remove
    removed = execute(
        InputModel(record=step1.record, operation="annotate", annotate_action="remove", feature_id="f_tag"),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert all(f.id != "f_tag" for f in removed.record.current.features)

    # Guard invalid set_origin on linear sequence
    lin = SequenceRecord.from_sequence("ACGTACGT", id="lin", topology="linear")
    with pytest.raises(ValueError, match="circular"):
        execute(InputModel(record=lin, operation="set_origin", position=2), SettingsModel(), _ctx(tmp_path))


@hyp_settings(max_examples=25, deadline=None)
@given(
    seq=st.text(alphabet="ACGT", min_size=30, max_size=90),
    rot=st.integers(min_value=0, max_value=200),
    ins=st.text(alphabet="ACGT", min_size=1, max_size=12),
)
def test_seq_edit_circular_properties_and_dag_reversibility(
    tmp_path_factory: pytest.TempPathFactory,
    seq: str,
    rot: int,
    ins: str,
) -> None:
    """Property-test circular set_origin invariance, revcomp involution, and DAG checkout reversibility."""
    ws = tmp_path_factory.mktemp("hyp_seq_edit")
    n = len(seq)
    offset = rot % n
    feat = Feature(id="f_wrap", start=n - 6, end=5, strand=1, type="misc_feature", label="wrap")
    rec = SequenceRecord.from_sequence(seq, id="prop", topology="circular", features=[feat])

    # 1. set_origin preserves extracted sequence of origin-spanning feature & full revcomp is involutive
    r1 = execute(InputModel(record=rec, operation="set_origin", position=offset), SettingsModel(), _ctx(ws))
    assert r1.record.current.length == n
    assert r1.record.sequence_str() == seq[offset:] + seq[:offset]
    f1 = r1.record.current.features[0]
    assert f1.to_interval().extract(
        r1.record.sequence_str(), "circular", molecule="DNA"
    ) == feat.to_interval().extract(seq, "circular", molecule="DNA")

    rc1 = execute(InputModel(record=r1.record, operation="revcomp"), SettingsModel(), _ctx(ws))
    rc2 = execute(InputModel(record=rc1.record, operation="revcomp"), SettingsModel(), _ctx(ws))
    assert rc2.record.sequence_str() == r1.record.sequence_str()
    assert rc2.record.current.features[0].strand == feat.strand

    # 2. Multi-step edit + DAG checkout back to root always recovers exact initial state
    s2 = execute(
        InputModel(record=rc2.record, operation="insert", position=min(5, n), sequence=ins),
        SettingsModel(),
        _ctx(ws),
    )
    root_back = checkout_state(s2.record, None)
    assert root_back.sequence_str() == seq
    assert len(root_back.current.features) == 1
    assert root_back.current.features[0].start == feat.start
    assert root_back.current.features[0].end == feat.end


def test_seq_edit_wave6_silent_site_domesticate_and_watermark(tmp_path: Path) -> None:
    """Verify Wave 6 silent_site removes BsaI and introduces BamHI inside CDS with 0 AA change."""
    from nuklain.tools.translate.codon_tables import get_genetic_code

    dna = "ATGGCTGGTCTCGAATTCGGATCTCTGGTTTAA"
    rec = SequenceRecord.from_sequence(
        dna,
        id="syn_cds",
        topology="linear",
        features=[Feature(id="cds1", type="CDS", label="syn", start=0, end=len(dna), strand=1)],
    )
    gc = get_genetic_code(1)
    orig_aa = "".join(gc.translate_codon(dna[i : i + 3]) for i in range(0, len(dna), 3))

    dom = execute(
        InputModel(record=rec, operation="silent_site", enzyme="BsaI", site_action="domesticate"),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert "GGTCTC" not in dom.record.sequence_str()
    dom_seq = dom.record.sequence_str()
    assert "".join(gc.translate_codon(dom_seq[i : i + 3]) for i in range(0, len(dom_seq), 3)) == orig_aa

    wm = execute(
        InputModel(record=dom.record, operation="silent_site", enzyme="BamHI", site_action="watermark"),
        SettingsModel(),
        _ctx(tmp_path),
    )
    wm_seq = wm.record.sequence_str()
    assert "GGATCC" in wm_seq
    assert "".join(gc.translate_codon(wm_seq[i : i + 3]) for i in range(0, len(wm_seq), 3)) == orig_aa
