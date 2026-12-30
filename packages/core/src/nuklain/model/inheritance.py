"""Shared coordinate-remapping helpers for feature, primer, and 3D-structure inheritance.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from pathlib import Path

from nuklain.model.intervals import CircularInterval, Strand, Topology
from nuklain.model.sequence import Feature, Primer, SequenceRecord, Structure3DRef

_DEFAULT_SKIP_FEATURE_IDS: frozenset[str] = frozenset({"__nkl_left_end", "__nkl_right_end"})

_AFFINITY_TAG_MOTIFS: tuple[tuple[str, str], ...] = (
    ("CATCACCATCACCATCAC", "6xHis"),
    ("CACCACCACCACCACCAC", "6xHis"),
    ("GACTACAAGGACGACGATGACAAG", "FLAG"),
    ("TGGAGCCACCCGCAGTTCGAAAAA", "Strep-tag II"),
)

# Core cloning restriction motifs (canonical palindromic + BsaI/BsmBI/BbsI/SapI) scanned on 5' tails.
_TAIL_ENZYME_MOTIFS: tuple[tuple[str, str], ...] = (
    ("EcoRI", "GAATTC"),
    ("BamHI", "GGATCC"),
    ("HindIII", "AAGCTT"),
    ("XhoI", "CTCGAG"),
    ("NdeI", "CATATG"),
    ("NcoI", "CCATGG"),
    ("NotI", "GCGGCCGC"),
    ("SalI", "GTCGAC"),
    ("PstI", "CTGCAG"),
    ("KpnI", "GGTACC"),
    ("SacI", "GAGCTC"),
    ("XbaI", "TCTAGA"),
    ("SmaI", "CCCGGG"),
    ("SpeI", "ACTAGT"),
    ("BglII", "AGATCT"),
    ("NheI", "GCTAGC"),
    ("AvrII", "CCTAGG"),
    ("EcoRV", "GATATC"),
    ("ApaI", "GGGCCC"),
    ("AgeI", "ACCGGT"),
    ("BclI", "TGATCA"),
    ("BsiWI", "CGTACG"),
    ("BsrGI", "TGTACA"),
    ("BstBI", "TTCGAA"),
    ("ClaI", "ATCGAT"),
    ("EagI", "CGGCCG"),
    ("HpaI", "GTTAAC"),
    ("MfeI", "CAATTG"),
    ("MluI", "ACGCGT"),
    ("NsiI", "ATGCAT"),
    ("SphI", "GCATGC"),
    ("StuI", "AGGCCT"),
    ("ScaI", "AGTACT"),
    ("PvuI", "CGATCG"),
    ("PvuII", "CAGCTG"),
    ("SbfI", "CCTGCAGG"),
    ("AscI", "GGCGCGCC"),
    ("PacI", "TTAATTAA"),
    ("PmeI", "GTTTAAAC"),
    ("SwaI", "ATTTAAAT"),
    ("BsaI", "GGTCTC"),
    ("BsmBI", "CGTCTC"),
    ("BbsI", "GAAGAC"),
    ("SapI", "GCTCTTC"),
)


def _compute_clipped_codon_start(
    old_codon_start: int,
    trimmed_5prime_nt: int,
) -> int:
    """Adjust GenBank 1-based `codon_start` when bases are removed from a CDS 5' end."""
    old_cs = old_codon_start if old_codon_start in {1, 2, 3} else 1
    return ((old_cs - 1 - trimmed_5prime_nt) % 3) + 1


def project_interval_annotations(
    parent: SequenceRecord,
    *,
    extract_start: int,
    extract_len: int,
    reverse_complemented: bool = False,
    lead_offset: int = 0,
    total_out_len: int | None = None,
    out_topology: Topology = "linear",
    include_partial: bool = True,
    skip_feature_ids: frozenset[str] = _DEFAULT_SKIP_FEATURE_IDS,
) -> tuple[list[Feature], list[Primer], list[Structure3DRef]]:
    """Project `features`, internal `primers`, and `structures_3d` onto an extracted DNA span.

    Handles circular origin-wrapping templates, partial/clipped boundary features
    (setting `qualifiers["partial"] = True`, `nkl_split_parent_id`, and CDS
    `codon_start`), optional `reverse_complemented` flips, and leading primer tails.
    """
    parent_len = parent.current.length
    eff_total_len = (lead_offset + extract_len) if total_out_len is None else total_out_len
    if extract_len <= 0 or parent_len <= 0 or eff_total_len <= 0:
        return [], [], []

    seen_feat_ids: set[str] = set()

    def _unique_fid(base_id: str) -> str:
        cand = base_id
        idx = 2
        while cand in seen_feat_ids:
            cand = f"{base_id}_{idx}"
            idx += 1
        seen_feat_ids.add(cand)
        return cand

    projected_features: list[Feature] = []
    for feat in parent.current.features:
        if feat.id in skip_feature_ids or bool(feat.qualifiers.get("nkl_terminal_end")):
            continue

        iv = feat.to_interval()
        if feat.start == feat.end:
            pos_rel = (
                (feat.start - extract_start) % parent_len
                if parent.topology == "circular"
                else (feat.start - extract_start)
            )
            if 0 <= pos_rel <= extract_len:
                out_pos = lead_offset + pos_rel
                new_strand: Strand = feat.strand
                if reverse_complemented:
                    out_pos = eff_total_len - out_pos
                    new_strand = -1 if feat.strand == 1 else 1
                projected_features.append(
                    feat.model_copy(
                        deep=True,
                        update={
                            "id": _unique_fid(feat.id),
                            "start": out_pos,
                            "end": out_pos,
                            "strand": new_strand,
                        },
                    )
                )
            continue

        orig_len = iv.length(parent_len, parent.topology)
        pieces: list[tuple[int, int, str | None, int]]
        if parent.topology == "circular":
            rot = iv.rotate(extract_start, parent_len)
            if rot.start == 0 and rot.end == parent_len and extract_len == parent_len:
                pieces = [(0, parent_len, None, 0)]
            elif rot.start <= rot.end:
                pieces = [(rot.start, rot.end, None, 0)]
            else:
                # Feature crossed extract_start (origin 0 in rotated frame): split into right + left pieces
                left_piece_len = parent_len - rot.start
                right_piece_len = rot.end
                if feat.strand == -1:
                    # -1 strand runs reverse (from rot.end down, then parent_len down to rot.start)
                    pieces = [
                        (rot.start, parent_len, "left", right_piece_len),
                        (0, rot.end, "right", 0),
                    ]
                else:
                    pieces = [
                        (rot.start, parent_len, "left", 0),
                        (0, rot.end, "right", left_piece_len),
                    ]
        else:
            pieces = [(iv.start - extract_start, iv.end - extract_start, None, 0)]

        for piece_s, piece_e, split_hint, upstream_piece_5p in pieces:
            ov_s = max(0, piece_s)
            ov_e = min(extract_len, piece_e)
            if ov_e <= ov_s:
                continue

            is_partial = (ov_s > piece_s) or (ov_e < piece_e) or (split_hint is not None)
            if is_partial and not include_partial:
                continue

            quals = dict(feat.qualifiers)
            fid_base = feat.id
            if is_partial:
                quals["partial"] = True
                quals["nkl_split_parent_id"] = str(quals.get("nkl_split_parent_id") or feat.id)
                quals["nkl_split_orig_len"] = orig_len
                if split_hint == "left" or (ov_e == extract_len and ov_e < piece_e):
                    quals["nkl_split_side"] = "left"
                elif split_hint == "right" or (ov_s == 0 and ov_s > piece_s):
                    quals["nkl_split_side"] = "right"
                fid_base = f"{feat.id}_part"

                if feat.type.upper() == "CDS":
                    if feat.strand == -1:
                        clipped_5p = upstream_piece_5p + max(0, piece_e - ov_e)
                    else:
                        clipped_5p = upstream_piece_5p + max(0, ov_s - piece_s)
                    if clipped_5p > 0:
                        raw_cs = quals.get("codon_start", 1)
                        try:
                            old_cs = int(raw_cs) if raw_cs is not None else 1
                        except (TypeError, ValueError):
                            old_cs = 1
                        quals["codon_start"] = _compute_clipped_codon_start(old_cs, clipped_5p)

            out_s = lead_offset + ov_s
            out_e = lead_offset + ov_e
            out_strand: Strand = feat.strand
            if reverse_complemented:
                fl = CircularInterval(start=out_s, end=out_e, strand=feat.strand).flip(
                    eff_total_len,
                    out_topology,
                )
                out_s, out_e, out_strand = fl.start, fl.end, fl.strand

            projected_features.append(
                feat.model_copy(
                    deep=True,
                    update={
                        "id": _unique_fid(fid_base),
                        "start": out_s,
                        "end": out_e,
                        "strand": out_strand,
                        "qualifiers": quals,
                    },
                )
            )

    projected_primers: list[Primer] = []
    for p in parent.current.primers:
        if p.start == 0 and p.end == 0:
            continue
        p_iv = CircularInterval(start=p.start, end=p.end, strand=p.strand)
        if parent.topology == "circular":
            rot_p = p_iv.rotate(extract_start, parent_len)
            if rot_p.start == 0 and rot_p.end == parent_len and extract_len == parent_len:
                ns, ne = 0, parent_len
            elif rot_p.start <= rot_p.end <= extract_len:
                ns, ne = rot_p.start, rot_p.end
            else:
                continue
        else:
            if p.start < extract_start or p.end > extract_start + extract_len:
                continue
            ns = p.start - extract_start
            ne = p.end - extract_start

        out_s = lead_offset + ns
        out_e = lead_offset + ne
        out_strand = p.strand
        if reverse_complemented:
            fl_p = CircularInterval(start=out_s, end=out_e, strand=p.strand).flip(
                eff_total_len,
                out_topology,
            )
            out_s, out_e, out_strand = fl_p.start, fl_p.end, fl_p.strand

        projected_primers.append(
            p.model_copy(
                deep=True,
                update={"start": out_s, "end": out_e, "strand": out_strand},
            )
        )

    projected_structs: list[Structure3DRef] = []
    for sref in parent.current.structures_3d:
        s_iv = CircularInterval(start=sref.dna_start, end=sref.dna_end, strand=1)
        if parent.topology == "circular":
            rot_s = s_iv.rotate(extract_start, parent_len)
            if rot_s.start == 0 and rot_s.end == parent_len and extract_len == parent_len:
                s_pieces = [(0, parent_len)]
            elif rot_s.start <= rot_s.end:
                s_pieces = [(rot_s.start, rot_s.end)]
            else:
                s_pieces = [(rot_s.start, parent_len), (0, rot_s.end)]
        else:
            s_pieces = [(sref.dna_start - extract_start, sref.dna_end - extract_start)]

        for ps, pe in s_pieces:
            ov_s = max(0, ps)
            ov_e = min(extract_len, pe)
            if ov_e <= ov_s:
                continue
            res_off = sref.residue_offset
            if ov_s > ps:
                res_off = res_off + ((ov_s - ps) // 3)

            out_s = lead_offset + ov_s
            out_e = lead_offset + ov_e
            if reverse_complemented:
                fl_s = CircularInterval(start=out_s, end=out_e, strand=1).flip(
                    eff_total_len,
                    out_topology,
                )
                out_s, out_e = fl_s.start, fl_s.end

            projected_structs.append(
                sref.model_copy(
                    deep=True,
                    update={
                        "dna_start": out_s,
                        "dna_end": out_e,
                        "residue_offset": res_off,
                    },
                )
            )

    projected_features.sort(key=lambda f: (f.start, f.end, f.type, f.id))
    projected_primers.sort(key=lambda p: (p.start, p.end, p.strand, p.name, p.id))
    projected_structs.sort(key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id))
    return projected_features, projected_primers, projected_structs


def _scan_motif_occurrences(
    seq: str,
    motif: str,
    window_start: int,
    window_end: int,
    tail_start: int,
    tail_end: int,
) -> list[tuple[int, int]]:
    hits: list[tuple[int, int]] = []
    sub = seq[window_start:window_end]
    for m in re.finditer(f"(?={re.escape(motif)})", sub):
        gs = window_start + m.start()
        ge = gs + len(motif)
        # Only annotate motifs that overlap at least 1 base inside the synthetic 5' primer tail.
        if gs < tail_end and ge > tail_start:
            hits.append((gs, ge))
    return hits


def annotate_primer_tail_sites(
    amplicon_seq: str,
    *,
    lead_tail_len: int,
    trail_tail_len: int,
    workspace_root: Path | None = None,
) -> list[Feature]:
    """Annotate standard cloning restriction sites & affinity tags introduced on 5' primer tails."""
    _ = workspace_root
    seq = "".join(amplicon_seq.split()).upper().replace("U", "T")
    n = len(seq)
    if n == 0 or (lead_tail_len < 4 and trail_tail_len < 4):
        return []

    windows: list[tuple[str, int, int, int, int]] = []
    if lead_tail_len >= 4:
        windows.append(("5p", 0, min(n, lead_tail_len + 8), 0, min(n, lead_tail_len)))
    if trail_tail_len >= 4:
        t_start = max(0, n - trail_tail_len)
        windows.append(("3p", max(0, t_start - 8), n, t_start, n))

    _comp = str.maketrans("ACGT", "TGCA")

    def _rc(s: str) -> str:
        return s[::-1].translate(_comp)

    out: list[Feature] = []
    seen_spans: set[tuple[int, int, str]] = set()

    for side_tag, w_s, w_e, tail_s, tail_e in windows:
        for enz_name, site in _TAIL_ENZYME_MOTIFS:
            motifs = [(site, 1)]
            rc_site = _rc(site)
            if rc_site != site:
                motifs.append((rc_site, -1))
            for motif_seq, strand_val in motifs:
                for gs, ge in _scan_motif_occurrences(seq, motif_seq, w_s, w_e, tail_s, tail_e):
                    key = (gs, ge, enz_name)
                    if key in seen_spans:
                        continue
                    seen_spans.add(key)
                    out.append(
                        Feature(
                            id=f"tail_{side_tag}_{enz_name}_{gs}",
                            start=gs,
                            end=ge,
                            strand=1 if strand_val == 1 else -1,
                            type="protein_bind",
                            label=f"{enz_name}_site",
                            color="#0EA5E9",
                            qualifiers={"engineered_tail": True, "enzyme": enz_name},
                        )
                    )

        for tag_seq, tag_label in _AFFINITY_TAG_MOTIFS:
            for cand_seq, tag_strand in ((tag_seq, 1), (_rc(tag_seq), -1)):
                for gs, ge in _scan_motif_occurrences(seq, cand_seq, w_s, w_e, tail_s, tail_e):
                    key = (gs, ge, tag_label)
                    if key in seen_spans:
                        continue
                    seen_spans.add(key)
                    out.append(
                        Feature(
                            id=f"tail_{side_tag}_{tag_label.replace(' ', '_')}_{gs}",
                            start=gs,
                            end=ge,
                            strand=1 if tag_strand == 1 else -1,
                            type="misc_feature",
                            label=tag_label,
                            color="#F59E0B",
                            qualifiers={"engineered_tail": True, "tag": tag_label},
                        )
                    )

    out.sort(key=lambda f: (f.start, f.end, f.label, f.id))
    return out
