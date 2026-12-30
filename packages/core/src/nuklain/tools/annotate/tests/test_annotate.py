"""Unit tests for the `annotate` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

import pytest

from nuklain.history.dag import checkout_state
from nuklain.model import CircularInterval, Feature, SequenceRecord, reverse_complement
from nuklain.registry import ActionContext
from nuklain.tools.annotate import InputModel, SettingsModel, execute
from nuklain.tools.translate.codon_tables import get_genetic_code


def _extract_part_dna(part_id: str) -> str:
    import tomllib

    toml_path = Path("configs/features/plasmid_core.toml")
    data = tomllib.loads(toml_path.read_text(encoding="utf-8"))
    for entry in data["features"]:
        if entry["id"] == part_id:
            return str(entry["seq"])
    raise KeyError(part_id)


def _synonymous_dna(protein: str) -> str:
    """Encode a peptide using rare/alternative codons so DNA similarity is low."""
    alt_codons = {
        "A": "GCG",
        "C": "TGT",
        "D": "GAT",
        "E": "GAA",
        "F": "TTT",
        "G": "GGG",
        "H": "CAT",
        "I": "ATA",
        "K": "AAA",
        "L": "CTA",
        "M": "ATG",
        "N": "AAT",
        "P": "CCG",
        "Q": "CAA",
        "R": "AGA",
        "S": "TCG",
        "T": "ACG",
        "V": "GTA",
        "W": "TGG",
        "Y": "TAT",
    }
    dna = "".join(alt_codons[aa] for aa in protein)
    # Sanity check standard genetic code round-trip
    table = get_genetic_code(1)
    translated = "".join(table.translate_codon(dna[i : i + 3]) for i in range(0, len(dna), 3))
    assert translated == protein
    return dna


def test_annotate_circular_origin_spanning_plus_and_minus(tmp_path: Path) -> None:
    t7_prom = _extract_part_dna("T7_promoter")  # 20 nt
    t7_term = _extract_part_dna("T7_terminator")  # 48 nt
    his6 = _extract_part_dna("His6_tag")  # 18 nt

    spacer_a = "ACGTCTGA" * 10  # 80 nt
    spacer_b = "TGCAACGT" * 10  # 80 nt

    # Place T7_promoter split across origin: last 8 nt at start, first 12 nt at end
    split = 12
    rc_term = reverse_complement(t7_term)
    seq = t7_prom[split:] + spacer_a + his6 + rc_term + spacer_b + t7_prom[:split]

    rec = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_circ_01",
        name="nkl_syn_circ_01",
        topology="circular",
    )
    out = execute(
        InputModel(record=rec, actor="agent"),
        SettingsModel(feature_libraries=["plasmid_core"]),
        ActionContext(workspace_root=tmp_path),
    )

    by_id = {hit.id: hit for hit in out.hits}
    assert "T7_promoter" in by_id
    t7_hit = by_id["T7_promoter"]
    assert t7_hit.wraps_origin is True
    assert t7_hit.strand == 1
    assert t7_hit.start > t7_hit.end
    extracted = CircularInterval(start=t7_hit.start, end=t7_hit.end, strand=t7_hit.strand).extract(
        seq, topology="circular", orient_by_strand=True
    )
    assert extracted == t7_prom

    assert "T7_terminator" in by_id
    term_hit = by_id["T7_terminator"]
    assert term_hit.strand == -1
    assert term_hit.wraps_origin is False
    assert (
        CircularInterval(start=term_hit.start, end=term_hit.end, strand=term_hit.strand).extract(
            seq, topology="circular", orient_by_strand=True
        )
        == t7_term
    )

    assert "His6_tag" in by_id
    his_hit = by_id["His6_tag"]
    assert his_hit.matched_via == "dna+protein"
    assert out.features_added == len(out.hits)
    assert len(out.record.history) == 1
    assert out.record.history[-1].tool == "annotate"
    assert out.record.history[-1].actor == "agent"

    # Reversing via DAG to root state (None) restores zero features, and checking out head restores them
    reverted = checkout_state(out.record, None)
    assert reverted.current.features == []
    reapplied = checkout_state(reverted, out.record.head_op)
    assert len(reapplied.current.features) == len(out.hits)


def test_annotate_fuzzy_snp_and_indel_matching(tmp_path: Path) -> None:
    ampr = _extract_part_dna("AmpR")
    # Introduce 2 SNPs and 1 single-base deletion near middle of AmpR (~861 nt -> >99% identity)
    mutated_ampr = (
        ampr[:200]
        + ("A" if ampr[200] != "A" else "G")
        + ampr[201:450]
        + ampr[451:600]  # 1-bp deletion at pos 450
        + ("C" if ampr[600] != "C" else "T")
        + ampr[601:]
    )
    seq = "GGTACC" + mutated_ampr + "GAATTC"
    out = execute(
        InputModel(sequence=seq, topology="linear"),
        SettingsModel(min_identity=0.9, min_coverage=0.85, resolve_overlaps=True),
        ActionContext(workspace_root=tmp_path),
    )

    by_id = {h.id: h for h in out.hits}
    assert "AmpR" in by_id
    ampr_hit = by_id["AmpR"]
    assert ampr_hit.identity >= 0.95
    assert ampr_hit.coverage >= 0.99
    assert ampr_hit.gaps >= 1


def test_annotate_six_frame_synonymous_protein_channel(tmp_path: Path) -> None:
    # Recode TEV protease + FLAG + HRV 3C peptide with synonymous codons having low DNA identity
    custom_toml = tmp_path / "custom_tags.toml"
    peptide = "ENLYFQGDYKDDDDK"
    canonical_dna = (
        "GAGAATCTGTATTTTCAGGGCGACTACAAAGATGACGATGACAAG"
    )
    recoded_dna = _synonymous_dna(peptide)
    custom_toml.write_text(
        f"""
[[features]]
id = "nkl_syn_fusion_tag"
label = "Synthetic TEV-FLAG fusion"
type = "CDS"
seq = "{canonical_dna}"
protein_seq = "{peptide}"
is_coding = true
color = "#10B981"
""",
        encoding="utf-8",
    )

    # Embed recoded DNA on reverse strand, starting in reading frame +1
    payload = reverse_complement(recoded_dna)
    seq = "A" * 10 + payload + "T" * 10
    out = execute(
        InputModel(sequence=seq, topology="linear", custom_library_path=custom_toml),
        SettingsModel(feature_libraries=[], search_protein=True, min_identity=0.95, min_coverage=0.95),
        ActionContext(workspace_root=tmp_path),
    )

    assert out.hits_found == 1
    hit = out.hits[0]
    assert hit.id == "nkl_syn_fusion_tag"
    assert hit.strand == -1
    assert hit.matched_via == "protein"
    assert hit.identity == 1.0
    assert hit.coverage == 1.0
    assert (
        CircularInterval(start=hit.start, end=hit.end, strand=-1).extract(
            seq, topology="linear", orient_by_strand=True
        )
        == recoded_dna
    )

    # Disabling search_protein drops synonymous-only match
    out_no_prot = execute(
        InputModel(sequence=seq, topology="linear", custom_library_path=custom_toml),
        SettingsModel(feature_libraries=[], search_protein=False),
        ActionContext(workspace_root=tmp_path),
    )
    assert out_no_prot.hits_found == 0


def test_annotate_iupac_fasta_and_workspace_override_and_overlap_toggle(tmp_path: Path) -> None:
    # Workspace config overrides built-in configs/features/
    ws_cfg = tmp_path / "configs" / "features" / "nkl_syn_ws_lib.toml"
    ws_cfg.parent.mkdir(parents=True, exist_ok=True)
    ws_cfg.write_text(
        """
library_id = "nkl_syn_ws_lib"

[[features]]
id = "nkl_syn_iupac_box"
label = "IUPAC Promoter Box"
type = "promoter"
pattern = "TTGACANNNNNNNNNNNNNNNNTATAAT"
is_coding = false

[[features]]
id = "nkl_syn_long_box"
label = "Extended Box"
type = "promoter"
seq = "TTGACATTTACTCAGCATCCCGTATAATGCT"
is_coding = false
""",
        encoding="utf-8",
    )

    fasta_lib = tmp_path / "motifs.fasta"
    fasta_lib.write_text(
        ">nkl_syn_fasta_motif\nGTTTAAACGCGGCCGC\n",
        encoding="utf-8",
    )

    seq = "CCCC" + "TTGACATTTACTCAGCATCCCGTATAATGCT" + "GTTTAAACGCGGCCGC" + "AAAA"
    out_resolved = execute(
        InputModel(
            sequence=seq,
            topology="linear",
            custom_library_path=fasta_lib,
            output_path=Path("annotated_out.nkl"),
        ),
        SettingsModel(feature_libraries=["nkl_syn_ws_lib"], resolve_overlaps=True),
        ActionContext(workspace_root=tmp_path),
    )
    ids_resolved = {h.id for h in out_resolved.hits}
    assert ids_resolved == {"nkl_syn_long_box", "nkl_syn_fasta_motif"}
    assert out_resolved.output_path == tmp_path / "annotated_out.nkl"
    assert out_resolved.output_path.is_file()

    out_all = execute(
        InputModel(sequence=seq, topology="linear", custom_library_path=fasta_lib),
        SettingsModel(feature_libraries=["nkl_syn_ws_lib"], resolve_overlaps=False),
        ActionContext(workspace_root=tmp_path),
    )
    assert {h.id for h in out_all.hits} == {
        "nkl_syn_iupac_box",
        "nkl_syn_long_box",
        "nkl_syn_fasta_motif",
    }


def test_annotate_skips_duplicate_existing_feature_and_validates_inputs(tmp_path: Path) -> None:
    t7 = _extract_part_dna("T7_promoter")
    seq = "GGCC" + t7 + "AATT"
    existing = Feature(
        id="pre_t7",
        start=4,
        end=4 + len(t7),
        strand=1,
        type="promoter",
        label="T7 promoter",
    )
    rec = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_dup_check",
        topology="linear",
        features=[existing],
    )
    out = execute(
        InputModel(record=rec),
        SettingsModel(feature_libraries=["plasmid_core"]),
        ActionContext(workspace_root=tmp_path),
    )
    assert out.hits_found == 1
    assert out.hits[0].feature_id == "pre_t7"
    assert out.features_added == 0
    assert len(out.record.current.features) == 1

    with pytest.raises(ValueError, match="DNA or RNA"):
        prot_rec = SequenceRecord.from_sequence("MHHHHHH", id="nkl_syn_prot", molecule="PROTEIN")
        execute(InputModel(record=prot_rec), SettingsModel(), ActionContext(workspace_root=tmp_path))

    with pytest.raises(ValueError, match="One of `record`, `input_path`, or `sequence`"):
        execute(InputModel(), SettingsModel(), ActionContext(workspace_root=tmp_path))

    with pytest.raises(FileNotFoundError):
        execute(
            InputModel(sequence="ATGC" * 10),
            SettingsModel(feature_libraries=["nkl_syn_nonexistent_lib"]),
            ActionContext(workspace_root=tmp_path),
        )
