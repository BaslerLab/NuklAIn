"""Wave 6 unit & integration tests: cloning strategy, wizards, protocols, and multistage guide.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
import re
from pathlib import Path

from nuklain.history.protocol import (
    build_cloning_protocol,
    build_construct_pedigree,
    export_cloning_protocol,
)
from nuklain.model import Feature, SequenceRecord
from nuklain.model.intervals import reverse_complement
from nuklain.registry import ActionContext, ToolRegistry
from nuklain.tools.cloning_strategy.schema import (
    InputModel as StrategyInputModel,
)
from nuklain.tools.cloning_strategy.schema import (
    SettingsModel as StrategySettingsModel,
)
from nuklain.tools.cloning_strategy.tool import execute as strategy_execute
from nuklain.wizards.engine import WizardEngine
from nuklain.wizards.registry import WizardRegistry
from nuklain.wizards.schema import WizardRunRequest

REPO_ROOT = Path(__file__).resolve().parents[2]
ATTRIBUTION = "Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"


def _make_engine() -> WizardEngine:
    return WizardEngine(
        WizardRegistry.discover(repo_root=REPO_ROOT),
        tool_registry=ToolRegistry.discover(repo_root=REPO_ROOT),
    )


def _pseudo_dna(length: int, seed: int = 17) -> str:
    """Deterministic non-palindromic, restriction-site-poor synthetic DNA."""
    bases = "ACGT"
    seq: list[str] = []
    state = seed
    for i in range(length):
        state = (state * 1103515245 + 12345 + i) & 0x7FFFFFFF
        seq.append(bases[(state >> 16) & 3])
    txt = "".join(seq)
    # Strip common Type IIS motifs used in Wave 6 tests so synthetic templates stay clean
    for motif, repl in (
        ("GGTCTC", "GGTATC"),
        ("GAGACC", "GAGATC"),
        ("CGTCTC", "CGTATC"),
        ("GAGACG", "GAGATG"),
        ("GCTCTTC", "GCTCATC"),
        ("GAAGAGC", "GAATAGC"),
        ("CCCGGG", "CCCTGG"),
        ("GAATTC", "GAATCC"),
    ):
        txt = txt.replace(motif, repl)
    return txt


def _make_synthetic_orf(length: int = 300, seed: int = 41) -> str:
    """Build a synthetic in-frame CDS (ATG ... sense codons ... TAA) without internal Type IIS sites."""
    assert length % 3 == 0 and length >= 60
    safe_codons = [
        "GCT", "GCC", "CAG", "GAG", "AAG", "TTG", "CTG", "ATC", "GTT", "ACT",
        "GGT", "GGC", "CCG", "CGT", "TAC", "AAC", "GAC", "TTC", "ATG", "TGG",
    ]
    codons = ["ATG"]
    state = seed
    n_mid = (length // 3) - 2
    for idx in range(n_mid):
        state = (state * 1664525 + 1013904223 + idx) & 0x7FFFFFFF
        codon = safe_codons[state % len(safe_codons)]
        codons.append(codon)
    codons.append("TAA")
    seq = "".join(codons)
    for motif in (
        "GGTCTC",
        "GAGACC",
        "CGTCTC",
        "GAGACG",
        "GCTCTTC",
        "GAAGAGC",
    ):
        while motif in seq:
            pos = seq.index(motif)
            c_idx = (pos // 3) * 3
            seq = seq[:c_idx] + "GCTGCT" + seq[c_idx + 6 :]
    return seq


def test_cloning_strategy_tier_jump_breakeven_and_oligo_tsv(tmp_path: Path) -> None:
    """cloning_strategy accurately detects >60 nt tier jumps, N* crossover, and TSV output."""
    ctx = ActionContext(workspace_root=tmp_path)

    # N=2 variants with 65 nt tails: 1-stage still beats Stage 1 upfront setup
    out_n2 = strategy_execute(
        StrategyInputModel(
            vector_length_bp=3000,
            insert_length_bp=714,
            n_variants=2,
            tail_len_nt=65,
            linker_ids=["(GGGGS)3"],
            tag_ids=["His6"],
            entry_enzyme="BsaI",
        ),
        StrategySettingsModel(),
        ctx,
    )
    assert out_n2.recommended_route == "direct_1stage"
    assert out_n2.breakeven_variants == 4
    assert out_n2.synthesis_tier_jump_triggered is True
    assert out_n2.direct_max_oligo_nt == 85
    assert out_n2.entry_max_oligo_nt <= 35

    # N=6 variants crosses break-even (N >= N*=4): switches to 2-stage Entry Vector
    tsv_path = tmp_path / "entry_oligos.tsv"
    out_n6 = strategy_execute(
        StrategyInputModel(
            vector_length_bp=3000,
            insert_length_bp=714,
            n_variants=6,
            tail_len_nt=65,
            linker_ids=["(GGGGS)3"],
            tag_ids=["His6"],
            entry_enzyme="BsaI",
            dropout_marker="sfGFP",
            vendor="IDT",
            output_path=tsv_path,
        ),
        StrategySettingsModel(),
        ctx,
    )
    assert out_n6.recommended_route == "entry_vector_2stage"
    assert out_n6.breakeven_variants == 4
    assert out_n6.entry_vector_design is not None
    assert out_n6.entry_vector_design.enzyme == "BsaI"
    assert out_n6.entry_vector_design.dropout_marker == "sfGFP"
    assert out_n6.entry_vector_design.max_insert_primer_nt <= 35
    stage2_oligos = [o for o in out_n6.oligo_order_sheet if o.name.startswith("Stage2_")]
    assert stage2_oligos and all(o.synthesis_tier == "desalt_<=60nt" and o.length_nt <= 60 for o in stage2_oligos)
    assert tsv_path.is_file()
    tsv_lines = tsv_path.read_text(encoding="utf-8").splitlines()
    assert tsv_lines[0].startswith("Name\tSequence_5_to_3\tLength_nt")
    assert len(tsv_lines) == 1 + len(out_n6.oligo_order_sheet)

    # ToolRegistry self-test also passes cleanly
    tr = ToolRegistry.discover(repo_root=REPO_ROOT)
    self_test = tr.self_test_tool("cloning_strategy")
    assert self_test["ok"] is True


def test_cloning_strategy_five_part_or_repeat_recommends_hierarchical(tmp_path: Path) -> None:
    """5+ fragments or shared >=16 bp repeats steer cloning_strategy to hierarchical_2stage."""
    ctx = ActionContext(workspace_root=tmp_path)

    out_5part = strategy_execute(
        StrategyInputModel(
            vector_length_bp=2800,
            insert_sequences=[_pseudo_dna(300, seed=10 + i) for i in range(4)],
            n_variants=1,
            tail_len_nt=20,
        ),
        StrategySettingsModel(),
        ctx,
    )
    assert out_5part.recommended_route == "hierarchical_2stage"

    shared_repeat = "GCTAGCTAGGCTAGGCTAGCTA"  # 22 bp identical motif
    out_repeat = strategy_execute(
        StrategyInputModel(
            vector_length_bp=2800,
            insert_sequences=[
                f"{_pseudo_dna(150, seed=1)}{shared_repeat}{_pseudo_dna(150, seed=2)}",
                f"{_pseudo_dna(150, seed=3)}{shared_repeat}{_pseudo_dna(150, seed=4)}",
            ],
            n_variants=1,
            tail_len_nt=20,
        ),
        StrategySettingsModel(),
        ctx,
    )
    assert out_repeat.recommended_route == "hierarchical_2stage"
    assert any("repeat" in w.lower() for w in out_repeat.warnings)


def test_multistage_entry_vector_wizard_bsai_sfgfp_and_sapi_lacz_pedigree(tmp_path: Path) -> None:
    """multistage_entry_vector produces Stage 1 Entry Vector + Stage 2 Construct with linked DAG & <=35 nt primers."""
    engine = _make_engine()

    backbone_seq = _pseudo_dna(1600, seed=55)
    backbone = SequenceRecord.from_sequence(
        backbone_seq,
        id="pSynReporter",
        name="pSynReporter",
        topology="circular",
        features=[
            Feature(
                id="kanR",
                type="CDS",
                label="KanR",
                start=300,
                end=1000,
                strand=1,
            )
        ],
    )
    orf_seq = _make_synthetic_orf(300, seed=71)
    orf_rec = SequenceRecord.from_sequence(orf_seq, id="ORF_Alpha", name="ORF_Alpha", topology="linear")

    # Preview mode writes no files to disk
    preview_res = engine.preview(
        WizardRunRequest(
            wizard_id="multistage_entry_vector",
            inputs={
                "vector": backbone,
                "insert": orf_rec,
                "entry_enzyme": "BsaI",
                "dropout_marker": "sfGFP",
                "c_terminal_linker": "(GGGGS)3",
                "c_terminal_tag": "His6",
                "planned_variants": 6,
                "chimeric_tail_nt": 65,
                "entry_vector_name": "pSyn_Entry_BsaI",
                "product_name": "pSyn_ORF_Alpha",
                "vendor": "IDT",
            },
            out_dir=str(tmp_path / "preview_out"),
        )
    )
    assert preview_res.status in {"ok", "warning"}
    assert not (tmp_path / "preview_out").exists()

    # Full execution with BsaI + sfGFP dropout
    out_dir = tmp_path / "bsai_run"
    res = engine.run(
        WizardRunRequest(
            wizard_id="multistage_entry_vector",
            inputs={
                "vector": backbone,
                "insert": orf_rec,
                "entry_enzyme": "BsaI",
                "dropout_marker": "sfGFP",
                "c_terminal_linker": "(GGGGS)3",
                "c_terminal_tag": "His6",
                "planned_variants": 6,
                "chimeric_tail_nt": 65,
                "entry_vector_name": "pSyn_Entry_BsaI",
                "product_name": "pSyn_ORF_Alpha",
                "vendor": "IDT",
            },
            out_dir=str(out_dir),
        )
    )
    assert len(res.constructs) == 2
    stage1_rec = SequenceRecord.model_validate(res.constructs[0])
    stage2_rec = SequenceRecord.model_validate(res.constructs[1])

    assert stage1_rec.id == "pSyn_Entry_BsaI"
    assert any(f.id == "entry_dropout_sfGFP" for f in stage1_rec.current.features)
    assert stage2_rec.current.length < stage1_rec.current.length + len(orf_seq)
    assert res.metrics["recommended_route"] == "entry_vector_2stage"
    assert res.metrics["stage2_max_primer_nt"] <= 35
    assert res.metrics["in_frame_ok"] is True

    # Linked 2-stage DAG pedigree: Stage 2 links directly to Stage 1 Entry Vector, Stage 1 links to backbone
    ped_stage1 = build_construct_pedigree(stage1_rec)
    ped_stage2 = build_construct_pedigree(stage2_rec)
    ped1_tools = {node.tool for node in ped_stage1.nodes if node.tool}
    ped2_ids = {node.id for node in ped_stage2.nodes}
    ped2_tools = {node.tool for node in ped_stage2.nodes if node.tool}
    assert ped_stage1.record_id == stage1_rec.id
    assert ped_stage2.record_id == stage2_rec.id
    assert "seq_edit" in ped1_tools
    assert stage1_rec.current.sha256 in ped2_ids
    assert {"seq_edit", "pcr", "golden_gate"}.issubset(ped2_tools)

    artifact_paths = [Path(a["path"]) for a in res.artifacts if a.get("path")]
    assert len(artifact_paths) == 2
    for ap in artifact_paths:
        assert ap.is_file()

    # Also test SapI + lacZ + Strep_II tag resolved directly from `inputs` (no settings_overrides)
    res_sapi = engine.preview(
        WizardRunRequest(
            wizard_id="multistage_entry_vector",
            inputs={
                "vector": backbone,
                "insert": orf_rec,
                "entry_enzyme": "SapI",
                "dropout_marker": "lacZ",
                "left_overhang": "ATG",
                "right_overhang": "GCT",
                "c_terminal_tag": "Strep_II",
                "planned_variants": 8,
                "chimeric_tail_nt": 70,
                "entry_vector_name": "pSyn_Entry_SapI",
                "product_name": "pSyn_SapI_Prod",
            },
        )
    )
    assert len(res_sapi.constructs) == 2
    assert res_sapi.metrics["entry_enzyme"] == "SapI"
    assert res_sapi.metrics["tag_id"] == "Strep_II"
    s1_sapi = SequenceRecord.model_validate(res_sapi.constructs[0])
    assert any(f.id == "entry_dropout_lacZ" for f in s1_sapi.current.features)
    assert any("Strep_II" in f.label for f in s1_sapi.current.features)
    assert "TGGAGCCACCCGCAGTTCGAAAAA" in s1_sapi.sequence_str()
    assert res_sapi.metrics["stage2_max_primer_nt"] <= 35

    # Explicit `Gibson_to_Entry` method selects Gibson Stage 1 assembly semantics
    res_gib_entry = engine.preview(
        WizardRunRequest(
            wizard_id="multistage_entry_vector",
            inputs={
                "vector": backbone,
                "insert": orf_rec,
                "cloning_method": "Gibson_to_Entry",
                "dropout_marker": "sfGFP",
                "linker_id": "GSG",
                "tag_id": "His6",
            },
        )
    )
    assert res_gib_entry.metrics["stage1_assembly_method"] == "gibson_to_entry"
    assert res_gib_entry.metrics["entry_enzyme"] == "BsaI"


def test_gibson_hifi_wizard_4part_and_8part_kinetics_repeat_hairpin_compat(tmp_path: Path) -> None:
    """Upgraded gibson_hifi supports 2-8 ordered parts, insert_records, 50C hairpins, >=16bp repeats, and NEB kinetics."""
    engine = _make_engine()

    # 1) 4-part native overlap circular assembly -> NEB 4+ part kinetics (60 min, 1:1 ratio)
    ov = 26
    blocks4 = [_pseudo_dna(260, seed=100 + i) for i in range(4)]
    parts4 = [
        SequenceRecord.from_sequence(
            blocks4[i] + blocks4[(i + 1) % 4][:ov],
            id=f"frag_{i + 1}",
            topology="linear",
        )
        for i in range(4)
    ]
    res4 = engine.run(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={
                "part_1": parts4[0],
                "part_2": parts4[1],
                "part_3": parts4[2],
                "part_4": parts4[3],
                "product_name": "pFourPart",
                "vendor": "Twist",
            },
            out_dir=str(tmp_path / "gib4"),
        )
    )
    assert res4.status in {"ok", "warning"}
    assert res4.metrics["fragment_count"] == 4
    assert res4.metrics["incubation_min"] == 60
    assert "1:1" in str(res4.metrics["recommended_molar_ratio"])
    rec4 = SequenceRecord.model_validate(res4.constructs[0])
    assert rec4.topology == "circular"
    assert rec4.current.length == sum(len(b) for b in blocks4)
    assert any(Path(a["path"]).suffix == ".tsv" and Path(a["path"]).is_file() for a in res4.artifacts if a.get("path"))

    # 2) 8-part ordered circular assembly via `fragments` list
    blocks8 = [_pseudo_dna(180, seed=200 + i) for i in range(8)]
    parts8 = [
        SequenceRecord.from_sequence(
            blocks8[i] + blocks8[(i + 1) % 8][:ov],
            id=f"p8_{i + 1}",
            topology="linear",
        )
        for i in range(8)
    ]
    res8 = engine.preview(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={"fragments": parts8, "product_name": "pEightPart"},
        )
    )
    assert res8.metrics["fragment_count"] == 8
    rec8 = SequenceRecord.model_validate(res8.constructs[0])
    assert rec8.current.length == sum(len(b) for b in blocks8)

    # 3) `insert_records` backwards compatibility + 2-part NEB kinetics (15 min, 1:2)
    vec2 = SequenceRecord.from_sequence(blocks4[0], id="vec2", topology="linear")
    ins2 = SequenceRecord.from_sequence(blocks4[1], id="ins2", topology="linear")
    res_compat = engine.preview(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={
                "vector_record": vec2,
                "insert_records": [ins2],
                "auto_design_primers": True,
                "product_name": "pCompat2",
            },
        )
    )
    assert res_compat.metrics["fragment_count"] == 2
    assert res_compat.metrics["incubation_min"] == 15
    assert "1:2" in str(res_compat.metrics["recommended_molar_ratio"])

    # 4) ssDNA 50C hairpin + >=16 bp internal repeat detection warnings
    # Build strong GC-rich stem-loop overlap: GCGCCCGCGTTTAAACGCGGGCGC (24 bp perfect palindrome)
    stem_loop = "GCGCCCGCGTTTAAACGCGGGCGC"
    rep_motif = "ACGTAGCTGACTGGCTAGCTAGCT"  # 24 bp repeat internal to fragments
    frag_hp_a = SequenceRecord.from_sequence(
        f"{_pseudo_dna(180, seed=31)}{rep_motif}{_pseudo_dna(120, seed=32)}{stem_loop}",
        id="hpA",
        topology="linear",
    )
    frag_hp_b = SequenceRecord.from_sequence(
        f"{stem_loop}{_pseudo_dna(180, seed=33)}{rep_motif}{_pseudo_dna(120, seed=34)}{frag_hp_a.sequence_str()[:24]}",
        id="hpB",
        topology="linear",
    )
    res_warn = engine.preview(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={"fragments": [frag_hp_a, frag_hp_b], "auto_design_primers": True},
            settings_overrides={"max_ssdna_hairpin_dg": -2.0, "repeat_check_bp": 16},
        )
    )
    warn_text = " ".join(res_warn.metrics["warnings"]).lower()
    assert "hairpin" in warn_text
    assert "repeat" in warn_text

    # 5) 3-part native-overlap assembly detects 20 bp (16-80 bp) internal repeat without false-positiving on terminal overlaps
    assert not any("homologous repeat" in w.lower() for w in res4.metrics["warnings"])
    rep20 = "ACGTAGCTGACTGGCTAGCT"  # 20 bp internal repeat (< max_overlap_bp)
    n3_b1 = _pseudo_dna(140, seed=61) + rep20 + _pseudo_dna(120, seed=62)
    n3_b2 = _pseudo_dna(140, seed=63) + rep20 + _pseudo_dna(120, seed=64)
    n3_b3 = _pseudo_dna(220, seed=65)
    nat_blocks = [n3_b1, n3_b2, n3_b3]
    nat_parts = [
        SequenceRecord.from_sequence(
            nat_blocks[i] + nat_blocks[(i + 1) % 3][:24],
            id=f"nat_{i + 1}",
            topology="linear",
        )
        for i in range(3)
    ]
    res_native_rep = engine.preview(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={"fragments": nat_parts, "auto_design_primers": False},
            settings_overrides={"repeat_check_bp": 16},
        )
    )
    assert any("homologous repeat (>=16 bp)" in w.lower() for w in res_native_rep.metrics["warnings"])


def test_soe_pcr_wizard_multi_fragment_and_linker_frame(tmp_path: Path) -> None:
    """soe_pcr wizard orchestrates the dynamic `soe_pcr` tool end-to-end with linkers & gel simulation."""
    engine = _make_engine()

    f1 = SequenceRecord.from_sequence(_pseudo_dna(220, seed=81), id="Promoter", topology="linear")
    f2 = SequenceRecord.from_sequence(_make_synthetic_orf(240, seed=82)[:-3], id="ORF_Left", topology="linear")
    f3 = SequenceRecord.from_sequence(_make_synthetic_orf(210, seed=83), id="ORF_Right", topology="linear")

    res = engine.run(
        WizardRunRequest(
            wizard_id="soe_pcr",
            inputs={
                "fragments": [f1, f2, f3],
                "linkers": "none, GSG",
                "product_name": "pSoeFusion",
                "vendor": "Microsynth",
            },
            out_dir=str(tmp_path / "soe_out"),
        )
    )
    assert res.status in {"ok", "warning"}
    assert res.metrics["fragment_count"] == 3
    assert res.metrics["primer_count"] == 6
    spliced = SequenceRecord.model_validate(res.constructs[0])
    assert spliced.topology == "linear"
    # GSG linker adds 9 bp ("GGTTCCGGT" or catalog GSG length) between fragment 2 and 3
    assert spliced.current.length == f1.current.length + f2.current.length + f3.current.length + 9
    assert len(res.gel_lanes) >= 4
    table_ids = {t["id"] for t in res.tables}
    assert {"soe_primers", "junction_preview", "thermocycler_protocol"}.issubset(table_ids)
    assert any(Path(a["path"]).suffix == ".tsv" and Path(a["path"]).is_file() for a in res.artifacts if a.get("path"))


def test_protocol_overhaul_ta_extension_opt_temp_dpni_pipetting_gel_and_controls() -> None:
    """protocol.py computes polymerase Ta, DMSO offset, extension s, opt_temp_c, DpnI, pmol->ng->uL, gel %, and 5 controls."""
    tr = ToolRegistry.discover(repo_root=REPO_ROOT)
    ctx = ActionContext(workspace_root=REPO_ROOT)

    template_seq = _pseudo_dna(400, seed=91) + "CCCGGG" + _pseudo_dna(330, seed=92) + "CGTCTC" + _pseudo_dna(420, seed=93)
    circular_plasmid = SequenceRecord.from_sequence(template_seq, id="pTemplateCirc", topology="circular")
    linear_template = SequenceRecord.from_sequence(template_seq, id="LinTemplate", topology="linear")

    # 1) PCR on circular plasmid (Q5 vs Taq + DMSO offset + DpnI advisory)
    fwd = template_seq[:22]
    rev = reverse_complement(template_seq[950:972])
    pcr_spec = tr.get("pcr")

    pcr_q5_out = pcr_spec.execute_fn(
        pcr_spec.input_model(record=circular_plasmid, fwd_primer=fwd, rev_primer=rev),
        pcr_spec.settings_model(polymerase="Q5", dmso_pct=0.0),
        ctx,
    )
    pcr_dmso_out = pcr_spec.execute_fn(
        pcr_spec.input_model(record=circular_plasmid, fwd_primer=fwd, rev_primer=rev),
        pcr_spec.settings_model(polymerase="Q5", dmso_pct=5.0),
        ctx,
    )
    pcr_taq_out = pcr_spec.execute_fn(
        pcr_spec.input_model(record=circular_plasmid, fwd_primer=fwd, rev_primer=rev),
        pcr_spec.settings_model(polymerase="Taq", dmso_pct=0.0),
        ctx,
    )
    pcr_lin_out = pcr_spec.execute_fn(
        pcr_spec.input_model(record=linear_template, fwd_primer=fwd, rev_primer=rev),
        pcr_spec.settings_model(polymerase="Q5"),
        ctx,
    )

    prot_q5 = build_cloning_protocol(
        pcr_q5_out.record,
        stock_concentrations_ng_ul={"pTemplateCirc": 50.0, pcr_q5_out.record.id: 100.0},
    )
    prot_dmso = build_cloning_protocol(pcr_dmso_out.record)
    prot_taq = build_cloning_protocol(pcr_taq_out.record)
    prot_lin = build_cloning_protocol(pcr_lin_out.record)

    tp_q5 = prot_q5.steps[-1].thermocycler_program
    tp_dmso = prot_dmso.steps[-1].thermocycler_program
    tp_taq = prot_taq.steps[-1].thermocycler_program
    assert tp_q5 is not None and tp_dmso is not None and tp_taq is not None

    assert tp_q5["polymerase"] == "Q5"
    assert math.isclose(tp_q5["annealing_temp_c"] - 3.0, tp_dmso["annealing_temp_c"], abs_tol=0.15)
    assert tp_q5["annealing_temp_c"] > tp_taq["annealing_temp_c"]
    # Extension ceil(0.972 kb * rate) -> Q5 (20 s/kb -> 20s) vs Taq (60 s/kb -> 59s)
    assert tp_taq["extension_sec"] > tp_q5["extension_sec"]
    assert tp_q5["extension_sec"] == math.ceil((pcr_q5_out.record.current.length / 1000.0) * 20.0)

    # DpnI advisory present for circular template, absent for linear template
    assert prot_q5.steps[-1].dpni_advisory is not None and "DpnI" in prot_q5.steps[-1].dpni_advisory
    assert prot_q5.dpni_advisories and len(prot_q5.dpni_advisories) == 1
    assert prot_lin.steps[-1].dpni_advisory is None
    assert not prot_lin.dpni_advisories

    # Mass & volume pipetting table
    assert prot_q5.mass_pipetting_table and len(prot_q5.mass_pipetting_table) >= 1
    first_row = prot_q5.mass_pipetting_table[0]
    assert first_row["mass_ng"] > 0
    if first_row["stock_ng_ul"] is not None:
        assert math.isclose(first_row["volume_ul"], first_row["mass_ng"] / first_row["stock_ng_ul"], abs_tol=0.05)

    # Mandatory 5 wet-lab controls in JSON, Markdown, and HTML
    ctrl_names = {c["control"] for c in (prot_q5.wet_lab_controls or [])}
    assert ctrl_names == {"NTC", "Uncut", "Vector-Only", "Parental (-)", "Positive (+)"}
    md_out = export_cloning_protocol(pcr_q5_out.record, format="markdown", stock_concentrations_ng_ul={"pTemplateCirc": 50.0})
    html_out = export_cloning_protocol(pcr_q5_out.record, format="html")
    for ctrl in ("NTC", "Uncut", "Vector-Only", "Parental (-)", "Positive (+)"):
        assert ctrl in md_out
        assert ctrl in html_out
    assert ATTRIBUTION in md_out
    assert ATTRIBUTION in html_out

    # 2) Digest sequential multi-temp (SmaI 25C + BsmBI 55C) & excised band & gel %
    dig_spec = tr.get("digest")
    dig_out = dig_spec.execute_fn(
        dig_spec.input_model(record=circular_plasmid, enzymes=["SmaI", "BsmBI"], select_fragment=0),
        dig_spec.settings_model(),
        ctx,
    )
    prot_dig = build_cloning_protocol(dig_out.fragments[0].record)
    dig_step = prot_dig.steps[-1]
    assert dig_step.thermocycler_program is not None
    assert dig_step.thermocycler_program["sequential"] is True
    assert dig_step.thermocycler_program["opt_temps_c"] == [25, 55]
    assert dig_step.excised_byproduct_bp and len(dig_step.excised_byproduct_bp) >= 1
    assert "25°C" in dig_step.thermocycling_or_incubation and "55°C" in dig_step.thermocycling_or_incubation
    assert prot_dig.agarose_gel_recommendation is not None
    assert prot_dig.agarose_gel_recommendation["agarose_pct"] in (0.8, 1.2, 1.8)
    assert len(prot_dig.agarose_gel_recommendation["all_digest_bands_bp"]) >= 2

    # Large plasmid >4 kb -> 0.8% agarose
    big_plasmid = SequenceRecord.from_sequence(_pseudo_dna(5200, seed=99), id="pLarge5kb", topology="circular")
    prot_big = build_cloning_protocol(big_plasmid)
    assert prot_big.agarose_gel_recommendation is not None
    assert prot_big.agarose_gel_recommendation["agarose_pct"] == 0.8


def test_multistage_cloning_guide_docs_and_attribution() -> None:
    """Wave 6 docs and READMEs carry attribution, break-even guide content, and no forbidden references."""
    required_paths = [
        REPO_ROOT / "docs" / "multistage_cloning_guide.md",
        REPO_ROOT / "docs" / "multistage_cloning_guide.html",
        REPO_ROOT / "packages" / "core" / "src" / "nuklain" / "tools" / "cloning_strategy" / "README.md",
        REPO_ROOT / "packages" / "core" / "src" / "nuklain" / "tools" / "cloning_strategy" / "README.html",
        REPO_ROOT / "configs" / "wizards" / "soe_pcr" / "README.md",
        REPO_ROOT / "configs" / "wizards" / "soe_pcr" / "README.html",
        REPO_ROOT / "configs" / "wizards" / "multistage_entry_vector" / "README.md",
        REPO_ROOT / "configs" / "wizards" / "multistage_entry_vector" / "README.html",
        REPO_ROOT / "configs" / "wizards" / "gibson_hifi" / "README.md",
        REPO_ROOT / "configs" / "wizards" / "gibson_hifi" / "README.html",
    ]
    for path in required_paths:
        assert path.is_file(), f"Missing doc file: {path}"
        txt = path.read_text(encoding="utf-8")
        normalized = re.sub(r"<[^>]+>", "", txt)
        assert ATTRIBUTION in normalized, f"Missing attribution in {path}"
        assert "Examples/" not in txt and "Agents_Scripts/" not in txt
