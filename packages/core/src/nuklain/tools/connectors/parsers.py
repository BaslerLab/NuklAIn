"""Format-specific parsers for NCBI, UniProt, RCSB PDB, AlphaFold DB, mmCIF, and BLAST.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import io
import json
import re
import xml.etree.ElementTree as ET
from typing import Any

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from nuklain.io.dispatch import loads_sequence
from nuklain.io.fasta import loads_fasta
from nuklain.io.genbank import loads_genbank
from nuklain.model import Feature, MoleculeType, SequenceRecord, Structure3DRef, Topology
from nuklain.tools.connectors.schema import BlastHit

_AA_3TO1: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "MSE": "M",
    "PHE": "F",
    "PRO": "P",
    "PYL": "O",
    "SEC": "U",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
_PROTEIN_ONLY_LETTERS = frozenset("EFILPQZJO")


def _infer_molecule(seq: str, hint: MoleculeType | None = None) -> MoleculeType:
    if hint is not None:
        return hint
    upper = seq.upper()
    if any(ch in _PROTEIN_ONLY_LETTERS for ch in upper):
        return "PROTEIN"
    if "U" in upper and "T" not in upper:
        return "RNA"
    return "DNA"


def _parse_fasta_fallback(text: str, default_molecule: MoleculeType | None = None) -> SequenceRecord:
    """Parse FASTA safely for both nucleic acid and protein sequences."""
    try:
        records = loads_fasta(text, default_molecule=default_molecule or "DNA", default_topology="linear")
        if records:
            rec = records[0]
            if default_molecule == "PROTEIN" or _infer_molecule(rec.sequence_str()) == "PROTEIN":
                return SequenceRecord.from_sequence(
                    rec.sequence_str(),
                    id=rec.id,
                    name=rec.name,
                    molecule="PROTEIN",
                    topology="linear",
                    notes=rec.current.notes,
                )
            return rec
    except Exception:
        pass

    header = "fetched_sequence"
    notes: str | None = None
    chunks: list[str] = []
    seen_header = False
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            if seen_header:
                break
            seen_header = True
            hdr = stripped[1:].strip()
            parts = hdr.split(maxsplit=1)
            raw_id = parts[0] if parts else "fetched_sequence"
            # Handle UniProt header sp|P42212|GFP_AEQVI -> P42212
            if "|" in raw_id:
                segments = [s for s in raw_id.split("|") if s]
                header = segments[1] if len(segments) >= 2 else segments[0]
            else:
                header = raw_id
            notes = parts[1].strip() if len(parts) > 1 else None
        else:
            chunks.append("".join(stripped.split()))

    seq_str = "".join(chunks).upper()
    if not seq_str:
        raise ValueError("FASTA payload contained no sequence residues.")
    mol = _infer_molecule(seq_str, default_molecule)
    return SequenceRecord.from_sequence(
        seq_str,
        id=header,
        name=header,
        molecule=mol,
        topology="linear" if mol == "PROTEIN" else "linear",
        notes=notes,
    )


def parse_ncbi_payload(
    text: str,
    accession: str | None = None,
    database: str = "nuccore",
) -> tuple[SequenceRecord, dict[str, Any]]:
    """Parse GenBank/GenPept, FASTA, NKL JSON, or Entrez JSON returned by NCBI."""
    stripped = text.lstrip()
    metadata: dict[str, Any] = {"source_format": "unknown"}

    if stripped.startswith("{") or stripped.startswith("["):
        data = json.loads(stripped)
        if isinstance(data, dict) and ("schema" in data or "schema_version" in data) and "current" in data:
            rec = SequenceRecord.model_validate(data)
            metadata["source_format"] = "nkl_json"
            return rec, metadata
        if isinstance(data, dict):
            seq_val = str(data.get("sequence") or data.get("seq") or "").strip().upper()
            rec_id = str(data.get("accession") or data.get("id") or accession or "ncbi_entry")
            mol = _infer_molecule(
                seq_val,
                "PROTEIN" if database in {"protein", "nr"} else None,
            )
            topo_raw = str(data.get("topology") or ("linear" if mol == "PROTEIN" else "circular"))
            topo: Topology = "circular" if topo_raw == "circular" else "linear"
            if seq_val:
                rec = SequenceRecord.from_sequence(
                    seq_val,
                    id=rec_id,
                    name=str(data.get("title") or data.get("name") or rec_id),
                    molecule=mol,
                    topology=topo,
                    notes=str(data.get("organism") or "") or None,
                )
                metadata["source_format"] = "json"
                if "organism" in data:
                    metadata["organism"] = data["organism"]
                return rec, metadata
        raise ValueError("Unrecognized JSON structure for NCBI sequence payload.")

    if stripped.startswith(">"):
        hint: MoleculeType | None = "PROTEIN" if database in {"protein", "nr"} else None
        rec = _parse_fasta_fallback(text, default_molecule=hint)
        if accession and rec.id == "fetched_sequence":
            rec = rec.model_copy(update={"id": accession, "name": accession})
        metadata["source_format"] = "fasta"
        return rec, metadata

    if "LOCUS " in stripped[:200] or stripped.startswith("LOCUS"):
        try:
            records = loads_genbank(text)
            if records:
                rec = records[0]
                metadata["source_format"] = "genbank"
                return rec, metadata
        except Exception:
            rec = loads_sequence(text, fmt="genbank")
            metadata["source_format"] = "genbank"
            return rec, metadata

    # Fallback: try BioPython/io.dispatch genbank/embl
    rec = loads_sequence(text, fmt="genbank")
    metadata["source_format"] = "genbank"
    return rec, metadata


def _extract_uniprot_pdb_refs(data: dict[str, Any], seq_len: int) -> list[Structure3DRef]:
    refs: list[Structure3DRef] = []
    seen: set[tuple[str, str]] = set()
    for xref in data.get("uniProtKBCrossReferences", []):
        if not isinstance(xref, dict) or xref.get("database") != "PDB":
            continue
        pdb_id = str(xref.get("id") or "").strip().upper()
        if not pdb_id:
            continue
        chains_val = ""
        for prop in xref.get("properties", []):
            if isinstance(prop, dict) and prop.get("key") == "Chains":
                chains_val = str(prop.get("value") or "")
                break
        # e.g. "A/B=1-238" or "A=10-200"
        chain_tokens = [c.strip() for c in chains_val.split("=")[0].split("/") if c.strip()] or ["A"]
        for chain in chain_tokens:
            if (pdb_id, chain) in seen:
                continue
            seen.add((pdb_id, chain))
            refs.append(
                Structure3DRef(
                    id=f"{pdb_id}_{chain}",
                    source=f"pdb:{pdb_id}",
                    chain=chain,
                    dna_start=0,
                    dna_end=0,
                    residue_offset=1,
                )
            )
    return refs


def parse_uniprot_payload(
    text: str,
    accession: str | None = None,
) -> tuple[SequenceRecord, list[Structure3DRef], dict[str, Any]]:
    """Parse UniProtKB JSON entry or UniProt FASTA response into a PROTEIN SequenceRecord."""
    stripped = text.lstrip()
    if stripped.startswith(">"):
        rec = _parse_fasta_fallback(text, default_molecule="PROTEIN")
        if accession and not rec.id:
            rec = rec.model_copy(update={"id": accession})
        return rec, [], {"source_format": "fasta"}

    data = json.loads(stripped)
    if not isinstance(data, dict):
        raise ValueError("Expected JSON object for UniProtKB response.")

    primary_acc = str(data.get("primaryAccession") or accession or "uniprot_entry")
    uniprot_id = str(data.get("uniProtkbId") or primary_acc)

    seq_block = data.get("sequence") or {}
    seq_val = str(seq_block.get("value") or data.get("seq") or "").strip().upper()
    if not seq_val:
        raise ValueError(f"UniProt entry {primary_acc!r} has an empty sequence.")

    protein_name = ""
    desc = data.get("proteinDescription") or {}
    rec_name = desc.get("recommendedName") or {}
    if isinstance(rec_name, dict):
        full_name = rec_name.get("fullName") or {}
        if isinstance(full_name, dict):
            protein_name = str(full_name.get("value") or "")

    organism_name = ""
    org_block = data.get("organism") or {}
    if isinstance(org_block, dict):
        organism_name = str(org_block.get("scientificName") or "")

    features: list[Feature] = []
    for idx, feat in enumerate(data.get("features", []), start=1):
        if not isinstance(feat, dict):
            continue
        loc = feat.get("location") or {}
        start_val = (loc.get("start") or {}).get("value")
        end_val = (loc.get("end") or {}).get("value")
        if isinstance(start_val, int) and isinstance(end_val, int) and 1 <= start_val <= end_val:
            features.append(
                Feature(
                    id=f"up_{idx}",
                    start=start_val - 1,
                    end=min(end_val, len(seq_val)),
                    strand=1,
                    type=str(feat.get("type") or "misc_feature"),
                    label=str(feat.get("description") or feat.get("type") or f"Feature {idx}"),
                )
            )

    refs = _extract_uniprot_pdb_refs(data, len(seq_val))
    note_parts = [p for p in [protein_name, organism_name] if p]
    record = SequenceRecord.from_sequence(
        seq_val,
        id=primary_acc,
        name=uniprot_id,
        molecule="PROTEIN",
        topology="linear",
        features=features,
        structures_3d=refs,
        notes="; ".join(note_parts) if note_parts else None,
    )
    meta: dict[str, Any] = {
        "source_format": "uniprot_json",
        "primary_accession": primary_acc,
        "uniprot_id": uniprot_id,
        "protein_name": protein_name or None,
        "organism": organism_name or None,
        "pdb_cross_refs": sorted({r.source.removeprefix("pdb:") for r in refs}),
    }
    return record, refs, meta


def _clean_mmcif_seq(raw: str) -> str:
    return "".join(ch for ch in raw.upper() if ch.isalpha())


def _split_mmcif_strands(raw: str) -> list[str]:
    return [tok.strip() for tok in raw.replace(";", ",").split(",") if tok.strip()]


def parse_mmcif(
    text: str,
    accession: str | None = None,
    provider: str = "rcsb_pdb",
) -> tuple[SequenceRecord | None, list[Structure3DRef], dict[str, Any]]:
    """Parse polymer sequence and chain references from mmCIF text offline."""
    mmcif = MMCIF2Dict(io.StringIO(text))  # type: ignore[no-untyped-call]

    entry_ids = mmcif.get("_entry.id")
    raw_entry_id = entry_ids[0] if isinstance(entry_ids, list) and entry_ids else entry_ids
    entry_id = str(raw_entry_id or accession or "structure_entry").strip()

    titles = mmcif.get("_struct.title")
    raw_title = titles[0] if isinstance(titles, list) and titles else titles
    title = str(raw_title).strip() if raw_title else None

    seqs_raw = mmcif.get("_entity_poly.pdbx_seq_one_letter_code_can") or mmcif.get(
        "_entity_poly.pdbx_seq_one_letter_code"
    )
    strands_raw = mmcif.get("_entity_poly.pdbx_strand_id")
    types_raw = mmcif.get("_entity_poly.type")

    seqs_list = seqs_raw if isinstance(seqs_raw, list) else ([seqs_raw] if seqs_raw else [])
    strands_list = (
        strands_raw if isinstance(strands_raw, list) else ([strands_raw] if strands_raw else [])
    )
    types_list = types_raw if isinstance(types_raw, list) else ([types_raw] if types_raw else [])

    refs: list[Structure3DRef] = []
    source_tag = f"alphafold:{entry_id}" if (provider == "alphafold_db" or entry_id.upper().startswith("AF-")) else f"pdb:{entry_id.upper()}"
    primary_seq = ""
    primary_mol: MoleculeType = "PROTEIN"

    if seqs_list:
        for idx, raw_seq in enumerate(seqs_list):
            cleaned = _clean_mmcif_seq(str(raw_seq))
            if not cleaned:
                continue
            poly_type = str(types_list[idx] if idx < len(types_list) else "").lower()
            if "deoxyribo" in poly_type:
                mol: MoleculeType = "DNA"
            elif "ribo" in poly_type:
                mol = "RNA"
            else:
                mol = _infer_molecule(cleaned, "PROTEIN")
            if not primary_seq:
                primary_seq = cleaned
                primary_mol = mol

            strand_str = str(strands_list[idx] if idx < len(strands_list) else "A")
            chains = _split_mmcif_strands(strand_str) or ["A"]
            for chain in chains:
                refs.append(
                    Structure3DRef(
                        id=f"{entry_id}_{chain}",
                        source=source_tag,
                        chain=chain,
                        dna_start=0,
                        dna_end=0,
                        residue_offset=1,
                    )
                )
    else:
        # Fallback for coordinate-only minimal mmCIF fixtures without _entity_poly
        comp_ids = mmcif.get("_atom_site.label_comp_id") or []
        asym_ids = mmcif.get("_atom_site.auth_asym_id") or mmcif.get("_atom_site.label_asym_id") or []
        seq_ids = mmcif.get("_atom_site.auth_seq_id") or mmcif.get("_atom_site.label_seq_id") or []
        if isinstance(comp_ids, str):
            comp_ids = [comp_ids]
        if isinstance(asym_ids, str):
            asym_ids = [asym_ids]
        if isinstance(seq_ids, str):
            seq_ids = [seq_ids]

        chain_residues: dict[str, list[tuple[int, str]]] = {}
        seen_res: set[tuple[str, str]] = set()
        for idx, comp in enumerate(comp_ids):
            chain = str(asym_ids[idx]) if idx < len(asym_ids) else "A"
            res_num_str = str(seq_ids[idx]) if idx < len(seq_ids) else str(idx + 1)
            if (chain, res_num_str) in seen_res:
                continue
            seen_res.add((chain, res_num_str))
            aa = _AA_3TO1.get(str(comp).upper(), "X")
            try:
                res_num = int(res_num_str)
            except ValueError:
                res_num = len(seen_res)
            chain_residues.setdefault(chain, []).append((res_num, aa))

        for chain, residues in chain_residues.items():
            residues_sorted = sorted(residues, key=lambda item: item[0])
            seq_candidate = "".join(aa for _, aa in residues_sorted)
            offset = residues_sorted[0][0] if residues_sorted else 1
            if not primary_seq and seq_candidate:
                primary_seq = seq_candidate
                primary_mol = "PROTEIN"
            refs.append(
                Structure3DRef(
                    id=f"{entry_id}_{chain}",
                    source=source_tag,
                    chain=chain,
                    dna_start=0,
                    dna_end=0,
                    residue_offset=offset,
                )
            )

    record: SequenceRecord | None = None
    if primary_seq:
        record = SequenceRecord.from_sequence(
            primary_seq,
            id=entry_id,
            name=entry_id,
            molecule=primary_mol,
            topology="linear",
            structures_3d=refs,
            notes=title,
        )

    metadata: dict[str, Any] = {
        "source_format": "mmcif",
        "entry_id": entry_id,
        "title": title,
        "chains": [r.chain for r in refs],
    }
    return record, refs, metadata


def parse_rcsb_entry_json(
    entry_data: dict[str, Any],
    polymer_data: dict[str, Any] | None = None,
    fasta_text: str | None = None,
    accession: str | None = None,
) -> tuple[SequenceRecord | None, list[Structure3DRef], dict[str, Any]]:
    """Combine RCSB PDB entry metadata JSON with polymer entity JSON or FASTA."""
    pdb_id = str(entry_data.get("rcsb_id") or accession or "PDB_ENTRY").upper()
    struct_block = entry_data.get("struct") or {}
    title = str(struct_block.get("title") or "") or None

    exptl_list = entry_data.get("exptl") or []
    method = (
        str(exptl_list[0].get("method") or "")
        if exptl_list and isinstance(exptl_list[0], dict)
        else None
    )

    info_block = entry_data.get("rcsb_entry_info") or {}
    resolution = info_block.get("resolution_combined")
    res_val = float(resolution[0]) if isinstance(resolution, list) and resolution else None

    seq_str = ""
    molecule: MoleculeType = "PROTEIN"
    chains: list[str] = []

    # Check inline entity_poly or polymer_entity response
    poly_source = polymer_data if polymer_data else entry_data
    entity_poly = poly_source.get("entity_poly") if isinstance(poly_source, dict) else None
    if isinstance(entity_poly, dict):
        seq_str = _clean_mmcif_seq(
            str(
                entity_poly.get("pdbx_seq_one_letter_code_can")
                or entity_poly.get("pdbx_seq_one_letter_code")
                or ""
            )
        )
        poly_type = str(entity_poly.get("type") or "").lower()
        if "deoxyribo" in poly_type:
            molecule = "DNA"
        elif "ribo" in poly_type:
            molecule = "RNA"
        strand_raw = str(entity_poly.get("pdbx_strand_id") or "")
        if strand_raw:
            chains = _split_mmcif_strands(strand_raw)

    if not chains and isinstance(polymer_data, dict):
        poly_ids = polymer_data.get("rcsb_polymer_entity_container_identifiers") or {}
        auth_ids = poly_ids.get("auth_asym_ids") or poly_ids.get("asym_ids") or []
        if isinstance(auth_ids, list):
            chains = [str(c) for c in auth_ids if str(c)]

    if not seq_str and isinstance(entry_data.get("sequence"), str):
        seq_str = _clean_mmcif_seq(str(entry_data["sequence"]))
    if not chains and isinstance(entry_data.get("chains"), list):
        chains = [str(c) for c in entry_data["chains"] if str(c)]

    if not seq_str and fasta_text:
        fasta_rec = _parse_fasta_fallback(fasta_text, default_molecule="PROTEIN")
        seq_str = fasta_rec.sequence_str()
        molecule = fasta_rec.molecule

    if not chains:
        chains = ["A"]

    refs = [
        Structure3DRef(
            id=f"{pdb_id}_{chain}",
            source=f"pdb:{pdb_id}",
            chain=chain,
            dna_start=0,
            dna_end=0,
            residue_offset=1,
        )
        for chain in chains
    ]

    record: SequenceRecord | None = None
    if seq_str:
        record = SequenceRecord.from_sequence(
            seq_str,
            id=pdb_id,
            name=pdb_id,
            molecule=molecule,
            topology="linear",
            structures_3d=refs,
            notes=title,
        )

    metadata: dict[str, Any] = {
        "source_format": "rcsb_pdb_json",
        "pdb_id": pdb_id,
        "title": title,
        "experimental_method": method,
        "resolution_angstrom": res_val,
        "chains": chains,
    }
    return record, refs, metadata


def parse_alphafold_json(
    payload: Any,
    accession: str | None = None,
) -> tuple[SequenceRecord | None, list[Structure3DRef], dict[str, Any]]:
    """Parse AlphaFold DB `/api/prediction/{accession}` JSON list or object."""
    if isinstance(payload, list):
        if not payload:
            raise ValueError(f"Empty prediction list returned by AlphaFold DB for {accession!r}.")
        entry = payload[0]
    elif isinstance(payload, dict):
        entry = payload
    else:
        raise ValueError("Unexpected JSON payload type for AlphaFold DB response.")

    if not isinstance(entry, dict):
        raise ValueError("AlphaFold prediction element must be a JSON object.")

    uniprot_acc = str(entry.get("uniprotAccession") or accession or "alphafold_target")
    entry_id = str(entry.get("entryId") or f"AF-{uniprot_acc}-F1")
    uniprot_id = str(entry.get("uniprotId") or uniprot_acc)
    seq_val = str(entry.get("uniprotSequence") or entry.get("sequence") or "").strip().upper()
    organism = str(entry.get("organismScientificName") or "") or None
    global_plddt = entry.get("globalMetricValue")

    ref = Structure3DRef(
        id=entry_id,
        source=f"alphafold:{uniprot_acc}",
        chain="A",
        dna_start=0,
        dna_end=0,
        residue_offset=1,
    )
    refs = [ref]
    record: SequenceRecord | None = None
    if seq_val:
        record = SequenceRecord.from_sequence(
            seq_val,
            id=entry_id,
            name=uniprot_id,
            molecule="PROTEIN",
            topology="linear",
            structures_3d=refs,
            notes=organism,
        )

    metadata: dict[str, Any] = {
        "source_format": "alphafold_json",
        "entry_id": entry_id,
        "uniprot_accession": uniprot_acc,
        "uniprot_id": uniprot_id,
        "organism": organism,
        "global_plddt": float(global_plddt) if isinstance(global_plddt, (int, float)) else None,
        "cif_url": entry.get("cifUrl"),
        "pdb_url": entry.get("pdbUrl"),
        "version": entry.get("latestVersion"),
    }
    return record, refs, metadata


def _parse_blast_json(data: dict[str, Any]) -> list[BlastHit]:
    hits_out: list[BlastHit] = []

    raw_hits: list[dict[str, Any]] = []
    query_len: int | None = None
    if "BlastOutput2" in data:
        bo2 = data.get("BlastOutput2") or []
        if isinstance(bo2, list) and bo2:
            search = (
                bo2[0].get("report", {}).get("results", {}).get("search", {})
                if isinstance(bo2[0], dict)
                else {}
            )
            qlen = search.get("query_len")
            query_len = int(qlen) if isinstance(qlen, int) and qlen > 0 else None
            raw_hits = list(search.get("hits") or [])
    elif "hits" in data and isinstance(data["hits"], list):
        qlen = data.get("query_len")
        query_len = int(qlen) if isinstance(qlen, int) and qlen > 0 else None
        raw_hits = list(data["hits"])

    for idx, hit in enumerate(raw_hits, start=1):
        if not isinstance(hit, dict):
            continue
        desc_list = hit.get("description") or []
        if isinstance(desc_list, list) and desc_list and isinstance(desc_list[0], dict):
            acc = str(desc_list[0].get("accession") or desc_list[0].get("id") or f"hit_{idx}")
            title = str(desc_list[0].get("title") or acc)
        else:
            acc = str(hit.get("accession") or hit.get("id") or f"hit_{idx}")
            title = str(hit.get("title") or acc)

        hsps = hit.get("hsps") or []
        if isinstance(hsps, list) and hsps and isinstance(hsps[0], dict):
            hsp = hsps[0]
            align_len = max(1, int(hsp.get("align_len") or 1))
            ident_cnt = int(hsp.get("identity") or 0)
            raw_id_pct = hsp.get("identity_pct")
            identity_pct = round(
                float(raw_id_pct) if raw_id_pct is not None else (100.0 * ident_cnt / align_len),
                3,
            )
            q_from = int(hsp.get("query_from") or 1)
            q_to = int(hsp.get("query_to") or align_len)
            s_from = int(hsp.get("hit_from") or 1)
            s_to = int(hsp.get("hit_to") or align_len)
            gaps = int(hsp.get("gaps") or 0)
            mismatches = int(hsp.get("mismatch") or max(0, align_len - ident_cnt - gaps))
            evalue = float(hsp.get("evalue") or 0.0)
            bit_score = float(hsp.get("bit_score") or 0.0)
        else:
            # Flat JSON hit shortcut support
            align_len = max(1, int(hit.get("alignment_length") or 1))
            identity_pct = float(hit.get("identity_pct") or 100.0)
            q_from = int(hit.get("query_start") or 1)
            q_to = int(hit.get("query_end") or align_len)
            s_from = int(hit.get("subject_start") or 1)
            s_to = int(hit.get("subject_end") or align_len)
            gaps = int(hit.get("gaps") or 0)
            mismatches = int(hit.get("mismatches") or 0)
            evalue = float(hit.get("evalue") or 0.0)
            bit_score = float(hit.get("bit_score") or 0.0)

        qcov = (
            round(100.0 * (abs(q_to - q_from) + 1) / query_len, 2)
            if query_len is not None and query_len > 0
            else None
        )
        hits_out.append(
            BlastHit(
                rank=idx,
                accession=acc,
                title=title,
                identity_pct=identity_pct,
                alignment_length=align_len,
                mismatches=mismatches,
                gaps=gaps,
                query_start=q_from,
                query_end=q_to,
                subject_start=s_from,
                subject_end=s_to,
                evalue=evalue,
                bit_score=bit_score,
                query_cover_pct=qcov,
            )
        )
    return hits_out


def _parse_blast_xml(text: str) -> list[BlastHit]:
    root = ET.fromstring(text)
    qlen_node = root.find(".//Iteration_query-len") or root.find(".//BlastOutput_query-len")
    query_len = int(qlen_node.text) if qlen_node is not None and qlen_node.text else None

    hits_out: list[BlastHit] = []
    for idx, hit_el in enumerate(root.findall(".//Hit"), start=1):
        acc = (hit_el.findtext("Hit_accession") or hit_el.findtext("Hit_id") or f"hit_{idx}").strip()
        title = (hit_el.findtext("Hit_def") or acc).strip()
        hsp = hit_el.find(".//Hsp")
        if hsp is None:
            continue
        align_len = max(1, int(hsp.findtext("Hsp_align-len") or "1"))
        ident = int(hsp.findtext("Hsp_identity") or "0")
        gaps = int(hsp.findtext("Hsp_gaps") or "0")
        mismatches = max(0, align_len - ident - gaps)
        q_from = int(hsp.findtext("Hsp_query-from") or "1")
        q_to = int(hsp.findtext("Hsp_query-to") or str(align_len))
        s_from = int(hsp.findtext("Hsp_hit-from") or "1")
        s_to = int(hsp.findtext("Hsp_hit-to") or str(align_len))
        evalue = float(hsp.findtext("Hsp_evalue") or "0.0")
        bit_score = float(hsp.findtext("Hsp_bit-score") or "0.0")
        identity_pct = round(100.0 * ident / align_len, 3)
        qcov = (
            round(100.0 * (abs(q_to - q_from) + 1) / query_len, 2)
            if query_len is not None and query_len > 0
            else None
        )
        hits_out.append(
            BlastHit(
                rank=idx,
                accession=acc,
                title=title,
                identity_pct=identity_pct,
                alignment_length=align_len,
                mismatches=mismatches,
                gaps=gaps,
                query_start=q_from,
                query_end=q_to,
                subject_start=s_from,
                subject_end=s_to,
                evalue=evalue,
                bit_score=bit_score,
                query_cover_pct=qcov,
            )
        )
    return hits_out


def _parse_blast_tabular(text: str) -> list[BlastHit]:
    hits_out: list[BlastHit] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        cols = stripped.split("\t")
        if len(cols) < 12:
            continue
        acc = cols[1]
        identity_pct = float(cols[2])
        align_len = int(cols[3])
        mismatches = int(cols[4])
        gaps = int(cols[5])
        q_from = int(cols[6])
        q_to = int(cols[7])
        s_from = int(cols[8])
        s_to = int(cols[9])
        evalue = float(cols[10])
        bit_score = float(cols[11])
        title = cols[12] if len(cols) > 12 and cols[12].strip() else acc
        hits_out.append(
            BlastHit(
                rank=len(hits_out) + 1,
                accession=acc,
                title=title,
                identity_pct=identity_pct,
                alignment_length=align_len,
                mismatches=mismatches,
                gaps=gaps,
                query_start=q_from,
                query_end=q_to,
                subject_start=s_from,
                subject_end=s_to,
                evalue=evalue,
                bit_score=bit_score,
            )
        )
    return hits_out


def parse_blast_output(text: str, max_hits: int = 10) -> tuple[list[BlastHit], str]:
    """Parse NCBI BLAST JSON2, XML, or outfmt 6/7 tabular output into sorted hits."""
    stripped = text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(stripped)
        hits = _parse_blast_json(data)
        fmt = "blast_json2"
    elif stripped.startswith("<"):
        hits = _parse_blast_xml(stripped)
        fmt = "blast_xml"
    else:
        hits = _parse_blast_tabular(text)
        fmt = "blast_tabular"

    sorted_hits = sorted(hits, key=lambda h: (-h.bit_score, h.evalue, h.accession))[:max_hits]
    renumbered = [hit.model_copy(update={"rank": i}) for i, hit in enumerate(sorted_hits, start=1)]
    return renumbered, fmt


def parse_qblast_put(text: str) -> tuple[str | None, float]:
    """Extract RID and RTOE from NCBI QBlast Put HTML/JSON response."""
    stripped = text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(stripped)
        rid_val = data.get("RID") or data.get("rid")
        rtoe_val = data.get("RTOE") or data.get("rtoe") or 0.0
        return (str(rid_val) if rid_val else None), float(rtoe_val)

    rid_match = re.search(r"RID\s*=\s*([A-Za-z0-9_-]+)", text)
    rtoe_match = re.search(r"RTOE\s*=\s*([0-9]+(?:\.[0-9]+)?)", text)
    rid = rid_match.group(1) if rid_match else None
    rtoe = float(rtoe_match.group(1)) if rtoe_match else 0.0
    return rid, rtoe


def parse_qblast_status(text: str) -> str:
    """Extract QBlast SearchInfo status ('WAITING', 'READY', 'FAILED', or 'UNKNOWN')."""
    stripped = text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(stripped)
        return str(data.get("Status") or data.get("status") or "UNKNOWN").upper()
    status_match = re.search(r"Status\s*=\s*([A-Za-z]+)", text)
    return status_match.group(1).upper() if status_match else "UNKNOWN"
