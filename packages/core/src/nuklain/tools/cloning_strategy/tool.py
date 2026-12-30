"""Multi-stage cloning strategy optimizer, synthesis tier cost model, and oligo sheet builder (`cloning_strategy`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import io
import json
import math
import tomllib
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from nuklain.io.dispatch import load_sequence
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_file
from nuklain.tools._common import load_tool_manifest, resolve_tool_input_path
from nuklain.tools.cloning_strategy.schema import (
    CloningRouteId,
    CostCurvePoint,
    EntryEnzyme,
    EntryVectorPlan,
    FailureRisk,
    InputModel,
    OligoOrderEntry,
    OligoSynthesisTier,
    OligoVendor,
    OutputModel,
    SettingsModel,
    StrategyPartSpec,
    StrategyRouteComparison,
)

_MANIFEST = load_tool_manifest(__file__)
_LINKERS_TAGS_REL = Path("configs") / "features" / "linkers_tags.toml"

# Built-in fallback linker / protease / tag catalog (hydrated with configs/features/linkers_tags.toml when present).
_DEFAULT_LINKER_TAG_CATALOG: dict[str, tuple[str, str]] = {
    "ggggs": ("GGTGGCGGTGGCTCT", "linker"),
    "(ggggs)3": ("GGTGGCGGTGGCTCTGGTGGCGGTGGCTCTGGTGGCGGTGGCTCT", "linker"),
    "ggggs3": ("GGTGGCGGTGGCTCTGGTGGCGGTGGCTCTGGTGGCGGTGGCTCT", "linker"),
    "eaaak2": ("GAAGCTGCTGCTAAAGAAGCTGCTGCTAAA", "linker"),
    "gsg": ("GGTTCCGGT", "linker"),
    "tev": ("GAAAACCTGTACTTCCAGGGT", "protease"),
    "hrv_3c": ("CTGGAAGTTCTGTTCCAGGGTCCG", "protease"),
    "factor_xa": ("ATCGAAGGTCGT", "protease"),
    "his6": ("CATCATCATCATCATCAT", "tag"),
    "his8": ("CATCATCATCATCATCATCATCAT", "tag"),
    "strep_ii": ("TGGAGCCATCCGCAGTTTGAAAAA", "tag"),
    "3xflag": (
        "GACTACAAAGACCATGACGGTGATTATAAAGATCATGACATCGATTACAAGGATGACGATGACAAG",
        "tag",
    ),
    "ha": ("TACCCATACGATGTTCCAGATTACGCT", "tag"),
    "myc": ("GAACAGAAACTGATTTCTGAAGAAGACCTG", "tag"),
    "sfgfp": ("ATGAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTT", "tag"),
    "mcherry": ("ATGGTGAGCAAGGGCGAGGAGGATAACATGGCCATCATCAAGGAGTTCATGCGCTTCAAGGTGCAC", "tag"),
}

_DEFAULT_NAMED_BP_OVERRIDES: dict[str, int] = {
    "sfgfp": 714,
    "mcherry": 708,
}


@dataclass(frozen=True)
class _ResolvedPart:
    id: str
    name: str
    length_bp: int
    seq: str | None
    linker_bp: int
    tag_bp: int
    overlap_bp: int | None
    tail_len_nt: int | None
    has_repeats: bool
    toxic_or_unstable: bool


def _load_linker_tag_map(workspace_root: Path | None) -> dict[str, tuple[str, int, str]]:
    """Load DNA sequences and bp lengths from `configs/features/linkers_tags.toml` with built-in fallbacks."""
    out: dict[str, tuple[str, int, str]] = {}
    for key, (seq, kind) in _DEFAULT_LINKER_TAG_CATALOG.items():
        bp = _DEFAULT_NAMED_BP_OVERRIDES.get(key, len(seq))
        out[key] = (seq, bp, kind)

    candidates: list[Path] = []
    resolved_cfg = resolve_config_file(_LINKERS_TAGS_REL, workspace_root=workspace_root)
    if resolved_cfg is not None:
        candidates.append(resolved_cfg)

    for path in candidates:
        if not path.is_file():
            continue
        try:
            raw = tomllib.loads(path.read_text(encoding="utf-8"))
        except Exception:
            continue
        for section in ("linkers", "proteases", "protease_sites", "tags", "entries"):
            sub = raw.get(section)
            if not isinstance(sub, dict):
                continue
            kind = "protease" if "protease" in section else section.rstrip("s")
            for item_id, meta in sub.items():
                if not isinstance(meta, dict):
                    continue
                dna = str(meta.get("dna_seq") or meta.get("dna") or meta.get("sequence") or "").strip().upper()
                length_bp = int(meta.get("length_bp") or len(dna) or 0)
                if not dna and length_bp <= 0:
                    continue
                key = str(item_id).strip().lower()
                fallback_dna = out[key][0] if key in out else ""
                resolved_dna = dna or fallback_dna
                out[key] = (resolved_dna, length_bp, kind)
                aliases = meta.get("aliases")
                if isinstance(aliases, list):
                    for alias in aliases:
                        alias_key = str(alias).strip().lower()
                        if alias_key:
                            out[alias_key] = (resolved_dna, length_bp, kind)
        for key, meta in raw.items():
            if key in {"schema", "description", "source", "codons", "codon_usage", "ecoli_codons"}:
                continue
            if isinstance(meta, dict) and ("dna_seq" in meta or "dna" in meta or "sequence" in meta):
                dna = str(meta.get("dna_seq") or meta.get("dna") or meta.get("sequence") or "").strip().upper()
                length_bp = int(meta.get("length_bp") or len(dna) or 0)
                if dna or length_bp > 0:
                    k = str(key).strip().lower()
                    fallback_dna = out[k][0] if k in out else ""
                    out[k] = (dna or fallback_dna, length_bp, str(meta.get("kind", "feature")))
    return out


def _resolve_part_spec(
    spec: StrategyPartSpec,
    idx: int,
    role: str,
    linker_map: dict[str, tuple[str, int, str]],
    workspace_root: Path,
) -> _ResolvedPart:
    rec: SequenceRecord | None = spec.record
    seq: str | None = spec.sequence.strip().upper() if spec.sequence else None
    pid = spec.id
    pname = spec.name
    length_bp = spec.length_bp

    if spec.input_path is not None:
        resolved = resolve_tool_input_path(spec.input_path, workspace_root)
        rec = load_sequence(resolved)

    if rec is not None:
        seq = rec.sequence_str().upper()
        length_bp = rec.current.length
        pid = pid or rec.id
        pname = pname or rec.name or rec.id
    elif seq is not None:
        length_bp = len(seq)

    resolved_id = pid or f"{role}_{idx + 1}"
    resolved_name = pname or resolved_id
    resolved_len = int(length_bp if length_bp is not None else (3200 if role == "vector" else 900))

    linker_bp = 0
    if spec.linker_id:
        lk = linker_map.get(spec.linker_id.strip().lower())
        linker_bp = lk[1] if lk is not None else 18

    tag_bp = 0
    if spec.tag_id:
        tg = linker_map.get(spec.tag_id.strip().lower())
        tag_bp = tg[1] if tg is not None else 24

    return _ResolvedPart(
        id=resolved_id,
        name=resolved_name,
        length_bp=resolved_len,
        seq=seq,
        linker_bp=linker_bp,
        tag_bp=tag_bp,
        overlap_bp=spec.overlap_bp,
        tail_len_nt=spec.tail_len_nt,
        has_repeats=spec.has_repeats,
        toxic_or_unstable=spec.toxic_or_unstable,
    )


def _detect_shared_repeats(parts: Sequence[_ResolvedPart], min_repeat_bp: int) -> list[str]:
    """Detect >=min_repeat_bp shared k-mers between distinct parts or self-repeats."""
    seqs = [(p.id, p.seq) for p in parts if p.seq and len(p.seq) >= min_repeat_bp]
    if not seqs:
        return []
    kmer_owners: dict[str, set[str]] = {}
    warnings: list[str] = []
    for pid, seq in seqs:
        seen_self: dict[str, int] = {}
        for i in range(0, len(seq) - min_repeat_bp + 1):
            kmer = seq[i : i + min_repeat_bp]
            kmer_owners.setdefault(kmer, set()).add(pid)
            if kmer in seen_self and i - seen_self[kmer] >= min_repeat_bp:
                warnings.append(f"Intra-part >={min_repeat_bp} bp repeat detected inside '{pid}'.")
                break
            seen_self.setdefault(kmer, i)

    cross_pairs: set[tuple[str, str]] = set()
    for owners in kmer_owners.values():
        if len(owners) >= 2:
            ordered = sorted(owners)
            cross_pairs.add((ordered[0], ordered[1]))
    for a, b in sorted(cross_pairs):
        warnings.append(f"Shared >={min_repeat_bp} bp homology repeat between '{a}' and '{b}'.")
    return warnings


def classify_oligo_tier(
    length_nt: int,
    settings: SettingsModel,
    *,
    vendor: OligoVendor = "IDT",
) -> tuple[OligoSynthesisTier, float, str, str, str]:
    """Return `(tier, unit_cost_usd, scale_nmol, purification, tier_warning)` for one oligo length."""
    if length_nt <= settings.desalt_max_nt:
        scale = "25nm" if vendor == "IDT" else ("0.01 umol" if vendor == "Eurofins" else "0.04 umol")
        return ("desalt_<=60nt", settings.desalt_cost_per_nt, scale, "Standard Desalt", "")
    if length_nt <= settings.page_max_nt:
        scale = "100nm" if vendor == "IDT" else ("0.05 umol" if vendor == "Eurofins" else "0.04 umol")
        warn = (
            f"Length {length_nt} nt > {settings.desalt_max_nt} nt: requires PAGE/HPLC purification tier "
            f"(${settings.page_cost_per_nt:.2f}/nt)."
        )
        return ("page_61_90nt", settings.page_cost_per_nt, scale, "PAGE", warn)
    if length_nt <= settings.ultramer_max_nt:
        scale = "4nmol Ultramer" if vendor == "IDT" else "Ultramer/PAGE"
        warn = (
            f"Length {length_nt} nt > {settings.page_max_nt} nt: requires Ultramer synthesis tier "
            f"(${settings.ultramer_cost_per_nt:.2f}/nt)."
        )
        return ("ultramer_91_200nt", settings.ultramer_cost_per_nt, scale, "Ultramer", warn)
    warn = (
        f"Length {length_nt} nt > {settings.ultramer_max_nt} nt: exceeds ssDNA oligo limit; "
        f"order as dsDNA gene fragment (${settings.gene_fragment_cost_per_bp:.2f}/bp)."
    )
    return ("gene_fragment_>200bp", settings.gene_fragment_cost_per_bp, "dsDNA gBlock", "Gene Fragment", warn)


def _make_oligo_entry(
    name: str,
    sequence_5_to_3: str,
    *,
    settings: SettingsModel,
    vendor: OligoVendor,
    five_prime_mod: str = "None",
    notes: str = "",
) -> OligoOrderEntry:
    seq_clean = "".join(sequence_5_to_3.split()).upper()
    length_nt = len(seq_clean)
    tier, unit_cost, scale, purif, warn = classify_oligo_tier(length_nt, settings, vendor=vendor)
    est_cost = round(length_nt * unit_cost, 2)
    return OligoOrderEntry(
        name=name,
        sequence_5_to_3=seq_clean,
        length_nt=length_nt,
        scale_nmol=scale,
        purification=purif,
        five_prime_mod=five_prime_mod,
        synthesis_tier=tier,
        unit_cost_usd=unit_cost,
        estimated_cost_usd=est_cost,
        cost_tier_warning=warn,
        notes=notes,
    )


def format_oligo_order_tsv(
    entries: Sequence[OligoOrderEntry],
    *,
    delimiter: str = "\t",
) -> str:
    """Format vendor-ready oligo order sheet (`IDT`/`Eurofins`/`Microsynth`/`Twist`) with >60 nt warnings."""
    buf = io.StringIO()
    columns = [
        "Name",
        "Sequence_5_to_3",
        "Length_nt",
        "Scale_nmol",
        "Purification",
        "5prime_Mod",
        "Notes/Cost_Tier_Warning",
    ]
    writer = csv.DictWriter(buf, fieldnames=columns, delimiter=delimiter, lineterminator="\n")
    writer.writeheader()
    for entry in entries:
        note_parts = [p for p in (entry.notes, entry.cost_tier_warning) if p]
        writer.writerow(
            {
                "Name": entry.name,
                "Sequence_5_to_3": entry.sequence_5_to_3,
                "Length_nt": entry.length_nt,
                "Scale_nmol": entry.scale_nmol,
                "Purification": entry.purification,
                "5prime_Mod": entry.five_prime_mod,
                "Notes/Cost_Tier_Warning": " | ".join(note_parts) if note_parts else "Standard desalt OK",
            }
        )
    return buf.getvalue()


def _synthetic_dna(length: int, seed_seq: str) -> str:
    if length <= 0:
        return ""
    unit = (seed_seq or "ATGCGTACGTAGCTAGCTAG").upper()
    reps = (length // len(unit)) + 1
    return (unit * reps)[:length]


def _entry_enzyme_specs(enzyme: EntryEnzyme) -> tuple[str, str, str, str, str, str]:
    """Return `(fwd_motif, rev_motif, site_seq, left_ov, right_ov, site_desc)` for `BsaI`/`BsmBI`/`SapI`."""
    if enzyme == "BsmBI":
        return "GCATCGTCTCA", "GCATCGTCTCA", "CGTCTC", "AATG", "GCTT", "CGTCTC(1/5)"
    if enzyme == "SapI":
        return "GCATGCTCTTC", "GCATGCTCTTC", "GCTCTTC", "ATG", "GCT", "GCTCTTC(1/4)"
    return "GCATGGTCTCA", "GCATGGTCTCA", "GGTCTC", "AATG", "GCTT", "GGTCTC(1/5)"


def _compute_breakeven(
    fixed_a: float,
    var_a: float,
    fixed_b: float,
    var_b: float,
) -> int | None:
    """Compute exact integer variant count N* where Route B total cost <= Route A total cost."""
    savings_per_variant = var_a - var_b
    if savings_per_variant <= 1e-9:
        return None
    if fixed_b <= fixed_a:
        return 1
    return int(math.ceil((fixed_b - fixed_a) / savings_per_variant))


def _tier_rank(tier: OligoSynthesisTier) -> int:
    return {
        "desalt_<=60nt": 0,
        "page_61_90nt": 1,
        "ultramer_91_200nt": 2,
        "gene_fragment_>200bp": 3,
    }[tier]


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Compare Direct 1-Stage, 2-Stage Entry Vector, and 2-Stage Hierarchical cloning architectures."""
    ws = ctx.workspace_root
    linker_map = _load_linker_tag_map(ws)

    raw_vectors: list[StrategyPartSpec] = list(inp.vectors)
    if inp.vector is not None:
        raw_vectors.insert(0, inp.vector)
    elif inp.vector_path is not None:
        raw_vectors.insert(0, StrategyPartSpec(input_path=inp.vector_path))
    elif inp.vector_sequence is not None:
        raw_vectors.insert(0, StrategyPartSpec(sequence=inp.vector_sequence))
    elif not raw_vectors:
        raw_vectors.append(StrategyPartSpec(id="pDest_Backbone", length_bp=inp.vector_length_bp))

    vectors = [_resolve_part_spec(v, idx, "vector", linker_map, ws) for idx, v in enumerate(raw_vectors)]

    raw_inserts: list[StrategyPartSpec] = list(inp.inserts)
    for rec in inp.insert_records:
        raw_inserts.append(StrategyPartSpec.model_validate(rec))
    for seq_txt in inp.insert_sequences:
        raw_inserts.append(StrategyPartSpec(sequence=seq_txt))
    for p in inp.insert_paths:
        raw_inserts.append(StrategyPartSpec(input_path=p))
    if not raw_inserts:
        raw_inserts.append(StrategyPartSpec(id="insert_1", length_bp=inp.insert_length_bp))

    inserts = [_resolve_part_spec(ins, idx, "insert", linker_map, ws) for idx, ins in enumerate(raw_inserts)]

    # Combine shared linkers/tags plus per-insert linker/tag annotations
    shared_linker_bp = sum(linker_map.get(lid.strip().lower(), ("", 18, "linker"))[1] for lid in inp.linker_ids)
    shared_tag_bp = sum(linker_map.get(tid.strip().lower(), ("", 24, "tag"))[1] for tid in inp.tag_ids)
    shared_elements = [*inp.tag_ids, *inp.linker_ids]

    extra_part_tail_bp = sum(p.linker_bp + p.tag_bp for p in inserts)
    total_parts_per_construct = len(vectors[:1]) + len(inserts)
    core_len = inp.primer_core_len_nt
    overlap_bp = inp.overlap_bp

    # Explicit tail length overrides auto-derived linker+tag+overlap tail
    explicit_tails = [p.tail_len_nt for p in inserts if p.tail_len_nt is not None]
    if inp.tail_len_nt is not None:
        direct_insert_tail_nt = inp.tail_len_nt
    elif explicit_tails:
        direct_insert_tail_nt = max(explicit_tails)
    else:
        direct_insert_tail_nt = overlap_bp + shared_linker_bp + shared_tag_bp + extra_part_tail_bp

    direct_insert_primer_len = core_len + direct_insert_tail_nt
    direct_backbone_primer_len = core_len + max(10, overlap_bp // 2)

    # Check repeat / toxic / complexity risk factors
    repeat_warnings = _detect_shared_repeats([*vectors, *inserts], settings.repeat_check_min_bp)
    has_repeats = inp.has_internal_repeats or any(p.has_repeats for p in [*vectors, *inserts]) or bool(repeat_warnings)
    is_toxic = inp.toxic_or_unstable or any(p.toxic_or_unstable for p in [*vectors, *inserts])
    n_var = inp.n_variants

    # ------------------------------------------------------------------
    # Route A: Direct 1-Stage Assembly (Gibson / SOE-PCR / RE)
    # ------------------------------------------------------------------
    direct_method_label = (
        "SOE-PCR + Cloning"
        if inp.direct_method == "soe_pcr"
        else ("Restriction / Ligation" if inp.direct_method == "restriction" else "Gibson / HiFi 1-Stage")
    )
    direct_fixed_oligos = [
        _make_oligo_entry(
            f"Direct_Vec_{vectors[0].id}_Fwd",
            _synthetic_dna(direct_backbone_primer_len, "ATCGGAATTCGCTAGCATGC"),
            settings=settings,
            vendor=inp.vendor,
            notes="Backbone linearization forward primer",
        ),
        _make_oligo_entry(
            f"Direct_Vec_{vectors[0].id}_Rev",
            _synthetic_dna(direct_backbone_primer_len, "GCATGCTAGCTAGCCAATTG"),
            settings=settings,
            vendor=inp.vendor,
            notes="Backbone linearization reverse primer",
        ),
    ]
    direct_var_sample_oligos: list[OligoOrderEntry] = []
    for p_idx, ins in enumerate(inserts, 1):
        ins_tail = ins.tail_len_nt if ins.tail_len_nt is not None else direct_insert_tail_nt
        core_f = (ins.seq[:core_len] if ins.seq and len(ins.seq) >= core_len else _synthetic_dna(core_len, "ATGGCTAGCAAAGGTGAACT"))
        core_r = (
            reverse_complement(ins.seq[-core_len:])
            if ins.seq and len(ins.seq) >= core_len
            else _synthetic_dna(core_len, "TTACTTGTACAGCTCGTCCA")
        )
        tail_f = _synthetic_dna(ins_tail, "GGTGGCGGTGGCTCTCATCATCATCATCATCATACTGCATCGATCG")
        tail_r = _synthetic_dna(ins_tail, "AGAGCCACCGCCACCGATGCGATCGATCGTACGTAGCTA")
        direct_var_sample_oligos.append(
            _make_oligo_entry(
                f"Direct_{ins.id}_v1_Fwd",
                tail_f + core_f,
                settings=settings,
                vendor=inp.vendor,
                notes=f"Direct chimeric forward primer (part {p_idx})",
            )
        )
        direct_var_sample_oligos.append(
            _make_oligo_entry(
                f"Direct_{ins.id}_v1_Rev",
                tail_r + core_r,
                settings=settings,
                vendor=inp.vendor,
                notes=f"Direct chimeric reverse primer (part {p_idx})",
            )
        )

    direct_fixed_nt = sum(o.length_nt for o in direct_fixed_oligos)
    direct_fixed_oligo_usd = round(sum(o.estimated_cost_usd for o in direct_fixed_oligos), 2)
    direct_per_var_nt = sum(o.length_nt for o in direct_var_sample_oligos)
    direct_per_var_oligo_usd = round(sum(o.estimated_cost_usd for o in direct_var_sample_oligos), 2)

    direct_fixed_total_usd = round(direct_fixed_oligo_usd + settings.direct_setup_reagent_usd, 2)
    direct_per_var_total_usd = round(direct_per_var_oligo_usd + settings.direct_per_variant_reagent_usd, 2)
    direct_total_nt = direct_fixed_nt + (n_var * direct_per_var_nt)
    direct_oligo_usd = round(direct_fixed_oligo_usd + (n_var * direct_per_var_oligo_usd), 2)
    direct_reagent_usd = round(settings.direct_setup_reagent_usd + (n_var * settings.direct_per_variant_reagent_usd), 2)
    direct_total_usd = round(direct_oligo_usd + direct_reagent_usd, 2)
    direct_all_oligos = [*direct_fixed_oligos, *direct_var_sample_oligos]
    direct_max_len = max((o.length_nt for o in direct_all_oligos), default=0)
    direct_highest_tier = max(direct_all_oligos, key=lambda o: _tier_rank(o.synthesis_tier)).synthesis_tier
    direct_tier_jumps = (
        sum(1 for o in direct_fixed_oligos if o.length_nt > settings.desalt_max_nt)
        + n_var * sum(1 for o in direct_var_sample_oligos if o.length_nt > settings.desalt_max_nt)
    )

    direct_risks: list[str] = []
    if direct_max_len > settings.desalt_max_nt:
        direct_risks.append(
            f"Chimeric primers ({direct_max_len} nt) exceed {settings.desalt_max_nt} nt desalt limit -> synthesis tier cost jump & higher 5' deletion/SNP rate."
        )
    if direct_max_len > 70:
        direct_risks.append("Long 5' overhang tails (>70 nt) elevate 3' snapback hairpin and dimer risk.")
    if total_parts_per_construct >= settings.max_direct_parts_before_hierarchical:
        direct_risks.append(
            f"{total_parts_per_construct}-fragment one-pot assembly lowers colony yield vs 2-stage modular cloning."
        )
    if has_repeats:
        direct_risks.append("Shared homologous repeats risk exonuclease-mediated deletion during 1-stage Gibson.")
    if is_toxic:
        direct_risks.append("Direct cloning of toxic/unstable cargo without repressed intermediate increases mutation rate.")

    direct_risk_level: FailureRisk = (
        "high" if len(direct_risks) >= 2 or total_parts_per_construct >= 6 else ("medium" if direct_risks else "low")
    )

    route_a = StrategyRouteComparison(
        route_id="direct_1stage",
        name=f"Route A — Direct 1-Stage ({direct_method_label})",
        architecture=f"Amplify {len(inserts)} insert(s) with {direct_insert_primer_len} nt primers + assemble directly into {vectors[0].id}.",
        bench_steps=2,
        turnaround_days=2.0,
        total_oligo_nt=direct_total_nt,
        fixed_oligo_nt=direct_fixed_nt,
        per_variant_oligo_nt=direct_per_var_nt,
        max_oligo_len_nt=direct_max_len,
        highest_oligo_tier=direct_highest_tier,
        synthesis_tier_jumps=direct_tier_jumps,
        fixed_cost_usd=direct_fixed_total_usd,
        per_variant_cost_usd=direct_per_var_total_usd,
        oligo_cost_usd=direct_oligo_usd,
        reagent_qc_cost_usd=direct_reagent_usd,
        total_cost_usd=direct_total_usd,
        failure_risk=direct_risk_level,
        risk_factors=direct_risks,
        sub_plans=[
            f"Step 1: PCR amplify {vectors[0].id} ({direct_backbone_primer_len} nt) and {len(inserts)} insert(s) ({direct_insert_primer_len} nt).",
            f"Step 2: 1-stage {direct_method_label} assembly -> transform -> colony PCR & whole-plasmid QC.",
        ],
    )

    # ------------------------------------------------------------------
    # Route B: 2-Stage Reusable Entry Vector -> Type IIS Destination
    # ------------------------------------------------------------------
    fwd_motif, rev_motif, site_seq, left_ov, right_ov, site_desc = _entry_enzyme_specs(inp.entry_enzyme)
    entry_tail_len = min(settings.entry_universal_tail_nt, max(12, len(fwd_motif) + len(left_ov)))
    universal_fwd_tail = f"{fwd_motif}{left_ov}"[: max(len(fwd_motif) + len(left_ov), entry_tail_len)]
    universal_rev_tail = f"{rev_motif}{reverse_complement(right_ov)}"[: max(len(rev_motif) + len(right_ov), entry_tail_len)]

    # Stage 1 Entry Vector setup oligos (shared backbone + flanking tags/linkers + Type IIS dropout cassette; all <=60 nt desalt)
    stage1_oligos: list[OligoOrderEntry] = [
        _make_oligo_entry(
            "Stage1_EntryVec_Backbone_Fwd",
            _synthetic_dna(44, "GCATGGTCTCAGCTTCGATCGATCGTACGATCGTAGCTAGCATG"),
            settings=settings,
            vendor=inp.vendor,
            notes=f"Linearize {vectors[0].id} introducing right {inp.entry_enzyme} overhang ({right_ov})",
        ),
        _make_oligo_entry(
            "Stage1_EntryVec_Backbone_Rev",
            _synthetic_dna(44, "GCATGGTCTCACATTATCATGATCGATCGATCGTAGCTAGCTAG"),
            settings=settings,
            vendor=inp.vendor,
            notes=f"Linearize {vectors[0].id} introducing left {inp.entry_enzyme} overhang ({left_ov})",
        ),
        _make_oligo_entry(
            f"Stage1_Dropout_{inp.dropout_marker}_Fwd",
            _synthetic_dna(48, "ATGATCGATCGTACGATCGTGGTCTCAAATGCATGAGCAAAGGAGAAG"),
            settings=settings,
            vendor=inp.vendor,
            notes=f"Amplify {inp.dropout_marker} visual dropout cassette (left {inp.entry_enzyme} site)",
        ),
        _make_oligo_entry(
            f"Stage1_Dropout_{inp.dropout_marker}_Rev",
            _synthetic_dna(48, "CTAGCTAGCTAGCTAATCGTGGTCTCAGCTTTTATTTGTAGAGCTCATC"),
            settings=settings,
            vendor=inp.vendor,
            notes=f"Amplify {inp.dropout_marker} visual dropout cassette (right {inp.entry_enzyme} site)",
        ),
        _make_oligo_entry(
            "Stage1_EntryVec_SeqVerify_Fwd",
            _synthetic_dna(22, "TGACCGGCAGCAAAATGTTGCAG"),
            settings=settings,
            vendor=inp.vendor,
            notes="Stage 1 Entry Vector Sanger verification primer",
        ),
        _make_oligo_entry(
            "Stage1_EntryVec_SeqVerify_Rev",
            _synthetic_dna(22, "CAGCACTGACCCTTTTGATTTC"),
            settings=settings,
            vendor=inp.vendor,
            notes="Stage 1 Entry Vector reverse Sanger verification primer",
        ),
    ]
    # Add short desalt junction oligos if shared tags/linkers are installed into the Entry Vector once
    for elem in shared_elements[:2]:
        stage1_oligos.append(
            _make_oligo_entry(
                f"Stage1_Chassis_{elem}_Junction",
                _synthetic_dna(46, "GGTGGCGGTGGCTCTCATCATCATCATCATCATGAAAACCTGTACT"),
                settings=settings,
                vendor=inp.vendor,
                notes=f"Install reusable '{elem}' module into Stage 1 Entry Vector",
            )
        )

    entry_var_sample_oligos: list[OligoOrderEntry] = []
    for p_idx, ins in enumerate(inserts, 1):
        core_f = (ins.seq[:core_len] if ins.seq and len(ins.seq) >= core_len else _synthetic_dna(core_len, "ATGGCTAGCAAAGGTGAACT"))
        core_r = (
            reverse_complement(ins.seq[-core_len:])
            if ins.seq and len(ins.seq) >= core_len
            else _synthetic_dna(core_len, "TTACTTGTACAGCTCGTCCA")
        )
        entry_var_sample_oligos.append(
            _make_oligo_entry(
                f"Stage2_{ins.id}_v1_{inp.entry_enzyme}_Fwd",
                f"{universal_fwd_tail}{core_f}",
                settings=settings,
                vendor=inp.vendor,
                notes=f"Universal short {inp.entry_enzyme} forward primer (<=35 nt desalt, part {p_idx})",
            )
        )
        entry_var_sample_oligos.append(
            _make_oligo_entry(
                f"Stage2_{ins.id}_v1_{inp.entry_enzyme}_Rev",
                f"{universal_rev_tail}{core_r}",
                settings=settings,
                vendor=inp.vendor,
                notes=f"Universal short {inp.entry_enzyme} reverse primer (<=35 nt desalt, part {p_idx})",
            )
        )

    entry_fixed_nt = sum(o.length_nt for o in stage1_oligos)
    entry_fixed_oligo_usd = round(sum(o.estimated_cost_usd for o in stage1_oligos), 2)
    entry_per_var_nt = sum(o.length_nt for o in entry_var_sample_oligos)
    entry_per_var_oligo_usd = round(sum(o.estimated_cost_usd for o in entry_var_sample_oligos), 2)

    entry_fixed_total_usd = round(entry_fixed_oligo_usd + settings.entry_stage1_reagent_qc_usd, 2)
    entry_per_var_total_usd = round(entry_per_var_oligo_usd + settings.entry_per_variant_reagent_usd, 2)
    entry_total_nt = entry_fixed_nt + (n_var * entry_per_var_nt)
    entry_oligo_usd = round(entry_fixed_oligo_usd + (n_var * entry_per_var_oligo_usd), 2)
    entry_reagent_usd = round(settings.entry_stage1_reagent_qc_usd + (n_var * settings.entry_per_variant_reagent_usd), 2)
    entry_total_usd = round(entry_oligo_usd + entry_reagent_usd, 2)
    entry_all_oligos = [*stage1_oligos, *entry_var_sample_oligos]
    entry_max_len = max((o.length_nt for o in entry_all_oligos), default=0)
    entry_var_max_len = max((o.length_nt for o in entry_var_sample_oligos), default=0)
    entry_highest_tier = max(entry_all_oligos, key=lambda o: _tier_rank(o.synthesis_tier)).synthesis_tier
    entry_tier_jumps = (
        sum(1 for o in stage1_oligos if o.length_nt > settings.desalt_max_nt)
        + n_var * sum(1 for o in entry_var_sample_oligos if o.length_nt > settings.desalt_max_nt)
    )

    entry_risks: list[str] = []
    if is_toxic:
        entry_risks.append("Requires domesticated internal Type IIS sites in inserts.")

    entry_plan = EntryVectorPlan(
        enzyme=inp.entry_enzyme,
        dropout_marker=inp.dropout_marker,
        left_overhang=left_ov,
        right_overhang=right_ov,
        cassette_motif_5_to_3=f"{left_ov}T{reverse_complement(site_seq)}-[_{inp.dropout_marker}_DROPOUT_]-{site_seq}A{right_ov}",
        universal_fwd_tail=universal_fwd_tail,
        universal_rev_tail=universal_rev_tail,
        max_insert_primer_nt=entry_var_max_len,
        shared_flanking_elements=shared_elements,
        stage1_oligos=stage1_oligos,
    )

    route_b = StrategyRouteComparison(
        route_id="entry_vector_2stage",
        name=f"Route B — 2-Stage Entry Vector -> {inp.entry_enzyme} Destination",
        architecture=(
            f"Build reusable {vectors[0].id} Entry Vector ({inp.dropout_marker} dropout + {site_desc}) once; "
            f"clone each variant with short {entry_var_max_len} nt universal {inp.entry_enzyme} primers."
        ),
        bench_steps=4,
        turnaround_days=4.0,
        total_oligo_nt=entry_total_nt,
        fixed_oligo_nt=entry_fixed_nt,
        per_variant_oligo_nt=entry_per_var_nt,
        max_oligo_len_nt=entry_max_len,
        highest_oligo_tier=entry_highest_tier,
        synthesis_tier_jumps=entry_tier_jumps,
        fixed_cost_usd=entry_fixed_total_usd,
        per_variant_cost_usd=entry_per_var_total_usd,
        oligo_cost_usd=entry_oligo_usd,
        reagent_qc_cost_usd=entry_reagent_usd,
        total_cost_usd=entry_total_usd,
        failure_risk="low" if not entry_risks else "medium",
        risk_factors=entry_risks,
        sub_plans=[
            f"Stage 1 (once): Assemble & verify {vectors[0].id}_{inp.entry_enzyme}_{inp.dropout_marker} Entry Vector.",
            f"Stage 2 (per variant): Amplify insert ({entry_var_max_len} nt desalt primers) -> 1-pot {inp.entry_enzyme} Golden Gate dropout selection.",
        ],
    )

    # ------------------------------------------------------------------
    # Route C: Hierarchical 2-Stage Sub-Assembly (5-8+ parts / repeats / toxic)
    # ------------------------------------------------------------------
    hier_fixed_oligos = [
        _make_oligo_entry(
            "Hier_SubAsm_Anchor_Fwd",
            _synthetic_dna(42, "ATGCTAGCTAGCATGCGATCGATCGTAGCTAGCTAGCATGCA"),
            settings=settings,
            vendor=inp.vendor,
            notes="Stage 1 sub-assembly vector linearization forward primer",
        ),
        _make_oligo_entry(
            "Hier_SubAsm_Anchor_Rev",
            _synthetic_dna(42, "TGCATGCTAGCTAGCTACGATCGATCGCATGCTAGCTAGCAT"),
            settings=settings,
            vendor=inp.vendor,
            notes="Stage 1 sub-assembly vector linearization reverse primer",
        ),
    ]
    hier_var_primer_len = min(55, max(38, core_len + overlap_bp))
    hier_var_oligos = [
        _make_oligo_entry(
            f"Hier_{ins.id}_SubPool_Fwd",
            _synthetic_dna(hier_var_primer_len, "GGAGACTCGATCGATCGTAGCTAGCATGCATGGCTAGCAAAG"),
            settings=settings,
            vendor=inp.vendor,
            notes="Hierarchical Stage 1/2 sub-assembly forward primer (<=55 nt desalt)",
        )
        for ins in inserts
    ] + [
        _make_oligo_entry(
            f"Hier_{ins.id}_SubPool_Rev",
            _synthetic_dna(hier_var_primer_len, "CGCTACTCGATCGATCGTAGCTAGCATGCTTACTTGTACAGC"),
            settings=settings,
            vendor=inp.vendor,
            notes="Hierarchical Stage 1/2 sub-assembly reverse primer (<=55 nt desalt)",
        )
        for ins in inserts
    ]

    hier_fixed_nt = sum(o.length_nt for o in hier_fixed_oligos)
    hier_fixed_oligo_usd = round(sum(o.estimated_cost_usd for o in hier_fixed_oligos), 2)
    hier_per_var_nt = sum(o.length_nt for o in hier_var_oligos)
    hier_per_var_oligo_usd = round(sum(o.estimated_cost_usd for o in hier_var_oligos), 2)
    hier_fixed_total_usd = round(hier_fixed_oligo_usd + settings.hierarchical_stage1_reagent_qc_usd, 2)
    hier_per_var_total_usd = round(hier_per_var_oligo_usd + settings.hierarchical_per_variant_reagent_usd, 2)
    hier_total_nt = hier_fixed_nt + (n_var * hier_per_var_nt)
    hier_oligo_usd = round(hier_fixed_oligo_usd + (n_var * hier_per_var_oligo_usd), 2)
    hier_reagent_usd = round(
        settings.hierarchical_stage1_reagent_qc_usd + (n_var * settings.hierarchical_per_variant_reagent_usd),
        2,
    )
    hier_total_usd = round(hier_oligo_usd + hier_reagent_usd, 2)
    hier_all = [*hier_fixed_oligos, *hier_var_oligos]
    hier_max_len = max((o.length_nt for o in hier_all), default=0)
    hier_highest_tier = max(hier_all, key=lambda o: _tier_rank(o.synthesis_tier)).synthesis_tier
    hier_risks: list[str] = []
    if is_toxic:
        hier_risks.append("Splits toxic/recombinogenic cassette across two decoupled steps.")

    route_c = StrategyRouteComparison(
        route_id="hierarchical_2stage",
        name="Route C — Hierarchical 2-Stage Sub-Assembly",
        architecture=(
            f"Split {total_parts_per_construct}-part construct into two <=4-fragment intermediate blocks, "
            "sequence-verify sub-assemblies, then integrate into destination."
        ),
        bench_steps=4,
        turnaround_days=4.5,
        total_oligo_nt=hier_total_nt,
        fixed_oligo_nt=hier_fixed_nt,
        per_variant_oligo_nt=hier_per_var_nt,
        max_oligo_len_nt=hier_max_len,
        highest_oligo_tier=hier_highest_tier,
        synthesis_tier_jumps=0 if hier_max_len <= settings.desalt_max_nt else n_var * len(hier_var_oligos),
        fixed_cost_usd=hier_fixed_total_usd,
        per_variant_cost_usd=hier_per_var_total_usd,
        oligo_cost_usd=hier_oligo_usd,
        reagent_qc_cost_usd=hier_reagent_usd,
        total_cost_usd=hier_total_usd,
        failure_risk="low",
        risk_factors=hier_risks,
        sub_plans=[
            "Stage 1: Assemble intermediate block A and block B (<=4 parts each, <=55 nt desalt primers).",
            "Stage 2: Join verified intermediate blocks into final destination backbone.",
        ],
    )

    routes = [route_a, route_b, route_c]
    breakeven_n = _compute_breakeven(
        direct_fixed_total_usd,
        direct_per_var_total_usd,
        entry_fixed_total_usd,
        entry_per_var_total_usd,
    )
    oligo_breakeven_n = _compute_breakeven(
        direct_fixed_oligo_usd,
        direct_per_var_oligo_usd,
        entry_fixed_oligo_usd,
        entry_per_var_oligo_usd,
    )

    # Cost curve across representative variant scales
    curve_points_n = sorted({1, 2, 3, 4, 5, 8, 12, 24, n_var})
    cost_curve: list[CostCurvePoint] = []
    for k_n in curve_points_n:
        c_a = round(direct_fixed_total_usd + k_n * direct_per_var_total_usd, 2)
        c_b = round(entry_fixed_total_usd + k_n * entry_per_var_total_usd, 2)
        c_c = round(hier_fixed_total_usd + k_n * hier_per_var_total_usd, 2)
        candidates_cost: tuple[tuple[CloningRouteId, float], ...] = (
            ("direct_1stage", c_a),
            ("entry_vector_2stage", c_b),
            ("hierarchical_2stage", c_c),
        )
        cheapest: CloningRouteId = min(candidates_cost, key=lambda item: item[1])[0]
        cost_curve.append(
            CostCurvePoint(
                n_variants=k_n,
                direct_total_usd=c_a,
                entry_vector_total_usd=c_b,
                hierarchical_total_usd=c_c,
                direct_oligo_nt=direct_fixed_nt + k_n * direct_per_var_nt,
                entry_vector_oligo_nt=entry_fixed_nt + k_n * entry_per_var_nt,
                cheapest_route=cheapest,
            )
        )

    # Recommendation logic balancing cost, synthesis tier jumps, part count, and repeat/toxicity risk
    tier_jump_triggered = direct_max_len > settings.desalt_max_nt
    needs_split = (
        total_parts_per_construct >= settings.max_direct_parts_before_hierarchical
        or has_repeats
        or is_toxic
    )
    if needs_split and (route_c.total_cost_usd <= route_b.total_cost_usd or n_var <= 2):
        recommended: CloningRouteId = "hierarchical_2stage"
        chosen_oligos = [*hier_fixed_oligos, *hier_var_oligos]
        rationale = (
            f"Recommended Hierarchical 2-Stage Sub-Assembly: {total_parts_per_construct}-part/repeat/toxic construct "
            f"carries '{direct_risk_level}' 1-stage failure risk, and 2-stage sub-assembly (${route_c.total_cost_usd:.2f}) "
            f"avoids building a reusable Entry Vector (${route_b.total_cost_usd:.2f}) for n_variants={n_var}."
        )
    elif breakeven_n is not None and n_var >= breakeven_n and route_b.total_cost_usd <= route_a.total_cost_usd:
        recommended = "entry_vector_2stage"
        chosen_oligos = [*stage1_oligos, *entry_var_sample_oligos]
        rationale = (
            f"Recommended 2-Stage Entry Vector ({inp.entry_enzyme} {inp.dropout_marker} dropout): "
            f"n_variants={n_var} >= break-even N*={breakeven_n} (Direct primers hit {direct_max_len} nt "
            f"'{direct_highest_tier}' vs {entry_var_max_len} nt desalt primers; saves "
            f"${direct_total_usd - entry_total_usd:.2f} total)."
        )
    else:
        recommended = "direct_1stage"
        chosen_oligos = [*direct_fixed_oligos, *direct_var_sample_oligos]
        be_msg = f"break-even N*={breakeven_n}" if breakeven_n is not None else "no Entry Vector break-even"
        rationale = (
            f"Recommended Direct 1-Stage ({direct_method_label}): n_variants={n_var} is cheaper "
            f"(${direct_total_usd:.2f} vs Entry ${entry_total_usd:.2f}; {be_msg}) and finishes in 2 bench steps."
        )

    warnings: list[str] = list(repeat_warnings)
    if tier_jump_triggered:
        warnings.append(
            f"Direct 1-Stage insert primers ({direct_max_len} nt) cross the >{settings.desalt_max_nt} nt "
            f"standard desalt threshold ({direct_highest_tier})."
        )
    if direct_risk_level == "high":
        warnings.append("Direct 1-Stage route carries HIGH failure risk; prefer 2-stage Entry Vector or Hierarchical assembly.")

    tsv_text = format_oligo_order_tsv(chosen_oligos)
    saved_path: Path | None = None
    if inp.output_path is not None:
        dst = inp.output_path if inp.output_path.is_absolute() else ctx.workspace_root / inp.output_path
        dst.parent.mkdir(parents=True, exist_ok=True)
        suffix = dst.suffix.lower()
        if suffix in {".tsv", ".csv"}:
            delim = "\t" if suffix == ".tsv" else ","
            dst.write_text(format_oligo_order_tsv(chosen_oligos, delimiter=delim), encoding="utf-8", newline="\n")
        else:
            # Build temporary output to serialize cleanly
            pass
        saved_path = dst

    out = OutputModel(
        recommended_route=recommended,
        rationale=rationale,
        n_variants=n_var,
        breakeven_variants=breakeven_n,
        oligo_breakeven_variants=oligo_breakeven_n,
        direct_max_oligo_nt=direct_max_len,
        entry_max_oligo_nt=entry_var_max_len,
        synthesis_tier_jump_triggered=tier_jump_triggered,
        routes=routes,
        cost_curve=cost_curve,
        entry_vector_design=entry_plan,
        oligo_order_sheet=chosen_oligos,
        oligo_order_tsv=tsv_text,
        warnings=warnings,
        output_path=saved_path,
    )
    if saved_path is not None and saved_path.suffix.lower() not in {".tsv", ".csv"}:
        saved_path.write_text(
            json.dumps(out.model_dump(mode="json"), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
    return out


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
