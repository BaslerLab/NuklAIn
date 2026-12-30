"""Hypothesis property tests for circular rotation, reverse complement, and DAG checkout.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Any

from hypothesis import given, settings
from hypothesis import strategies as st
from nuklain.history.dag import (
    apply_patch_fwd,
    apply_patch_rev,
    checkout_state,
    diff_states,
    record_operation,
)
from nuklain.io.nkl_json import dumps_nkl, loads_nkl
from nuklain.model import (
    CircularInterval,
    CurrentState,
    Feature,
    MoleculeType,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)

_DNA_IUPAC = "ATGCRYSWKMBDHVNatgcryswkmbdhvn"
_RNA_IUPAC = "AUGCRYSWKMBDHVNaugcryswkmbdhvn"
_ACGT = "ACGT"


def _dna_seq(min_len: int = 1, max_len: int = 250) -> st.SearchStrategy[str]:
    return st.text(alphabet=_ACGT, min_size=min_len, max_size=max_len)


@given(data=st.data())
@settings(max_examples=100, deadline=None)
def test_circular_interval_rotation_invariance(data: st.DataObject) -> None:
    """Rotating a circular sequence and its intervals preserves extracted slices and lengths."""
    seq = data.draw(_dna_seq(1, 250))
    seq_len = len(seq)
    start = data.draw(st.integers(min_value=0, max_value=seq_len - 1))
    # Generate non-empty intervals (normal, origin-spanning, or full circle) and empty points.
    kind = data.draw(st.sampled_from(["normal", "full", "empty", "wrap"]))
    if kind == "full" or seq_len == 1:
        iv = CircularInterval(start=0, end=seq_len, strand=data.draw(st.sampled_from([-1, 1])))
    elif kind == "empty":
        iv = CircularInterval(start=start, end=start, strand=data.draw(st.sampled_from([-1, 1])))
    elif kind == "wrap" and start > 1:
        end = data.draw(st.integers(min_value=1, max_value=start - 1))
        iv = CircularInterval(start=start, end=end, strand=data.draw(st.sampled_from([-1, 1])))
    else:
        end = data.draw(st.integers(min_value=start + 1, max_value=seq_len))
        iv = CircularInterval(start=start, end=end, strand=data.draw(st.sampled_from([-1, 1])))

    offset = data.draw(st.integers(min_value=-seq_len * 3, max_value=seq_len * 3))
    offset2 = data.draw(st.integers(min_value=-seq_len * 2, max_value=seq_len * 2))

    shift = offset % seq_len
    rotated_seq = seq[shift:] + seq[:shift]
    rotated_iv = iv.rotate(offset, seq_len)

    assert rotated_iv.length(seq_len, "circular") == iv.length(seq_len, "circular")
    if iv.start == 0 and iv.end == seq_len:
        assert rotated_iv.extract(rotated_seq, "circular") == rotated_seq
    else:
        assert rotated_iv.extract(rotated_seq, "circular") == iv.extract(seq, "circular")
        assert rotated_iv.extract(
            rotated_seq, "circular", orient_by_strand=True
        ) == iv.extract(seq, "circular", orient_by_strand=True)

    # Rotation invertibility and additive homomorphism.
    assert rotated_iv.rotate(-offset, seq_len) == iv
    assert iv.rotate(offset, seq_len).rotate(offset2, seq_len) == iv.rotate(
        offset + offset2, seq_len
    )

    pos = data.draw(st.integers(min_value=0, max_value=seq_len - 1))
    assert rotated_iv.contains((pos - shift) % seq_len, seq_len, "circular") == iv.contains(
        pos, seq_len, "circular"
    )


@given(data=st.data())
@settings(max_examples=100, deadline=None)
def test_reverse_complement_and_interval_flip_invariance(data: st.DataObject) -> None:
    """Reverse complement is an involution and flipping intervals preserves oriented slices."""
    mol: MoleculeType = data.draw(st.sampled_from(["DNA", "RNA"]))
    alphabet = _DNA_IUPAC if mol == "DNA" else _RNA_IUPAC
    seq = data.draw(st.text(alphabet=alphabet, min_size=1, max_size=200))
    seq_len = len(seq)

    rc = reverse_complement(seq, mol)
    assert len(rc) == seq_len
    assert reverse_complement(rc, mol) == seq

    topology: Topology = data.draw(st.sampled_from(["linear", "circular"]))
    start = data.draw(st.integers(min_value=0, max_value=seq_len - 1))
    if topology == "circular" and start > 1 and data.draw(st.booleans()):
        end = data.draw(st.integers(min_value=1, max_value=start - 1))
    else:
        end = data.draw(st.integers(min_value=start + 1, max_value=seq_len))
    strand: Strand = data.draw(st.sampled_from([-1, 1]))
    iv = CircularInterval(start=start, end=end, strand=strand)

    flipped = iv.flip(seq_len, topology)
    assert flipped.strand == -strand
    assert flipped.length(seq_len, topology) == iv.length(seq_len, topology)
    assert flipped.extract(rc, topology, orient_by_strand=True, molecule=mol) == iv.extract(
        seq, topology, orient_by_strand=True, molecule=mol
    )
    assert flipped.flip(seq_len, topology) == iv


@given(data=st.data())
@settings(max_examples=60, deadline=None)
def test_multistep_branched_dag_checkout_and_diff_roundtrip(data: st.DataObject) -> None:
    """Random branched sequences of edits + feature deltas round-trip losslessly via checkout."""
    topology: Topology = data.draw(st.sampled_from(["circular", "linear"]))
    init_seq = data.draw(_dna_seq(15, 120))
    init_feat = Feature(
        id="f_init",
        start=2,
        end=min(10, len(init_seq)),
        strand=data.draw(st.sampled_from([-1, 1])),
        type="CDS",
        label="init_cds",
    )
    root = SequenceRecord.from_sequence(
        init_seq,
        id="pRandom",
        topology=topology,
        features=[init_feat],
    )
    root_snapshot = root.model_copy(deep=True)

    snapshots: dict[str | None, CurrentState] = {None: root.current.model_copy(deep=True)}
    recorded_ops: list[str] = []
    record = root
    next_feat_num = 1

    num_steps = data.draw(st.integers(min_value=3, max_value=14))
    for step_idx in range(num_steps):
        # Periodically branch from an earlier recorded op_id.
        if recorded_ops and data.draw(st.integers(min_value=0, max_value=4)) == 0:
            branch_target = data.draw(st.sampled_from(recorded_ops))
            record = checkout_state(record, branch_target)

        cur_seq = record.sequence_str()
        cur_len = len(cur_seq)
        available_ops = ["ins", "feat_add"]
        if cur_len >= 4:
            available_ops.extend(["del", "rep"])
        if topology == "circular" and cur_len >= 2:
            available_ops.append("rot")
        if record.current.features:
            available_ops.append("feat_del")

        op_kind = data.draw(st.sampled_from(available_ops))
        fwd: list[dict[str, Any]] = []

        if op_kind == "ins":
            pos = data.draw(st.integers(min_value=0, max_value=cur_len))
            insert_txt = data.draw(_dna_seq(1, 20))
            fwd.append({"ins": [pos, insert_txt]})
        elif op_kind == "del":
            if topology == "circular" and cur_len >= 6 and data.draw(st.booleans()):
                start = data.draw(st.integers(min_value=2, max_value=cur_len - 1))
                end = data.draw(st.integers(min_value=1, max_value=start - 1))
                del_len = (cur_len - start) + end
            else:
                start = data.draw(st.integers(min_value=0, max_value=cur_len - 1))
                end = data.draw(st.integers(min_value=start + 1, max_value=cur_len))
                del_len = end - start
            fwd.append({"del": [start, end]})
            new_len = cur_len - del_len
            for f in record.current.features:
                if f.start > new_len or f.end > new_len or (f.start == new_len and f.end < new_len):
                    fwd.append({"feat_del": f.id})
        elif op_kind == "rep":
            if topology == "circular" and cur_len >= 6 and data.draw(st.booleans()):
                start = data.draw(st.integers(min_value=2, max_value=cur_len - 1))
                end = data.draw(st.integers(min_value=1, max_value=start - 1))
                rep_span = (cur_len - start) + end
            else:
                start = data.draw(st.integers(min_value=0, max_value=cur_len - 1))
                end = data.draw(st.integers(min_value=start + 1, max_value=cur_len))
                rep_span = end - start
            rep_txt = data.draw(_dna_seq(1, 18))
            fwd.append({"rep": [start, end, rep_txt]})
            new_len = cur_len - rep_span + len(rep_txt)
            for f in record.current.features:
                if f.start > new_len or f.end > new_len or (f.start == new_len and f.end < new_len):
                    fwd.append({"feat_del": f.id})
        elif op_kind == "rot":
            offset = data.draw(st.integers(min_value=-cur_len * 2, max_value=cur_len * 2))
            fwd.append({"rot": offset})
        elif op_kind == "feat_add":
            fid = f"f_{next_feat_num}"
            next_feat_num += 1
            f_start = data.draw(st.integers(min_value=0, max_value=max(0, cur_len - 1)))
            f_end = data.draw(st.integers(min_value=f_start, max_value=cur_len))
            feat = Feature(
                id=fid,
                start=f_start,
                end=f_end,
                strand=data.draw(st.sampled_from([-1, 1])),
                type="CDS",
                label=f"lbl_{fid}",
            )
            fwd.append({"feat_add": feat.model_dump(mode="json")})
        else:
            victim = data.draw(st.sampled_from(record.current.features))
            fwd.append({"feat_del": victim.id})

        before_json = dumps_nkl(record)
        updated = record_operation(
            record,
            tool="seq_edit",
            fwd=fwd,
            params={"step": step_idx, "kind": op_kind},
        )
        # Input record must never be mutated.
        assert dumps_nkl(record) == before_json
        assert updated.head_op is not None

        snapshots[updated.head_op] = updated.current.model_copy(deep=True)
        recorded_ops.append(updated.head_op)
        record = updated

    # Original root must remain untouched.
    assert dumps_nkl(root) == dumps_nkl(root_snapshot)

    # Check out every recorded state + root in randomized order.
    targets: list[str | None] = [None, *recorded_ops]
    shuffled = data.draw(st.permutations(targets))
    final_frozen = dumps_nkl(record)

    checked_records: list[SequenceRecord] = []
    for target in shuffled:
        restored = checkout_state(record, target)
        assert dumps_nkl(record) == final_frozen
        assert restored.current == snapshots[target]
        if target is not None:
            assert restored.head_op == target
        else:
            assert restored.head_op is None
        # Round-trip through .nkl serialization preserves exact state and DAG.
        reloaded = loads_nkl(dumps_nkl(restored))
        assert reloaded.current == snapshots[target]
        checked_records.append(restored)

    # Verify diff_states produces valid bidirectional patches between arbitrary DAG states.
    if len(checked_records) >= 2:
        state_a, state_b = checked_records[0], checked_records[-1]
        diff = diff_states(state_a, state_b)
        fwd_applied = apply_patch_fwd(state_a, diff.patch)
        rev_applied = apply_patch_rev(state_b, diff.patch)
        assert fwd_applied.current.seq == state_b.current.seq
        assert {f.id: f for f in fwd_applied.current.features} == {
            f.id: f for f in state_b.current.features
        }
        assert rev_applied.current.seq == state_a.current.seq
        assert {f.id: f for f in rev_applied.current.features} == {
            f.id: f for f in state_a.current.features
        }
