"""Multi-format sequence I/O package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.io.abif import (
    ABIF_TRACE_FEATURE_ID,
    AbifTraceMetadata,
    DoublePeakCall,
    build_synthetic_abif_bytes,
    dumps_fastq,
    extract_abif_trace,
    load_abif,
    load_fastq,
    load_scf,
    loads_abif,
    loads_fastq,
    loads_scf,
    mott_quality_trim,
)
from nuklain.io.dispatch import (
    SUPPORTED_FORMATS,
    default_extension,
    detect_format,
    dumps_delimited,
    dumps_sequence,
    dumps_sequences,
    load_sequence,
    load_sequences,
    loads_delimited,
    loads_sequence,
    loads_sequences,
    normalize_format,
    save_sequence,
    save_sequences,
)
from nuklain.io.embl import dumps_embl, load_embl, loads_embl, save_embl
from nuklain.io.fasta import dumps_fasta, infer_molecule_type, load_fasta, loads_fasta, save_fasta
from nuklain.io.genbank import dumps_genbank, load_genbank, loads_genbank, save_genbank
from nuklain.io.gff3 import dumps_gff3, load_gff3, loads_gff3, save_gff3
from nuklain.io.nkl_json import dumps_nkl, load_nkl, loads_nkl, save_nkl
from nuklain.io.opencloning import (
    dumps_opencloning,
    load_opencloning,
    loads_opencloning,
    save_opencloning,
)
from nuklain.io.snapgene_io import (
    dumps_snapgene,
    load_snapgene,
    loads_snapgene,
    save_snapgene,
    sequence_record_to_sgff,
    sgff_to_sequence_record,
)

__all__ = [
    "ABIF_TRACE_FEATURE_ID",
    "AbifTraceMetadata",
    "DoublePeakCall",
    "SUPPORTED_FORMATS",
    "build_synthetic_abif_bytes",
    "default_extension",
    "detect_format",
    "dumps_delimited",
    "dumps_embl",
    "dumps_fasta",
    "dumps_fastq",
    "dumps_genbank",
    "dumps_gff3",
    "dumps_nkl",
    "dumps_opencloning",
    "dumps_sequence",
    "dumps_sequences",
    "dumps_snapgene",
    "extract_abif_trace",
    "infer_molecule_type",
    "load_abif",
    "load_embl",
    "load_fasta",
    "load_fastq",
    "load_genbank",
    "load_gff3",
    "load_nkl",
    "load_opencloning",
    "load_scf",
    "load_sequence",
    "load_sequences",
    "load_snapgene",
    "loads_abif",
    "loads_delimited",
    "loads_embl",
    "loads_fasta",
    "loads_fastq",
    "loads_genbank",
    "loads_gff3",
    "loads_nkl",
    "loads_opencloning",
    "loads_scf",
    "loads_sequence",
    "loads_sequences",
    "loads_snapgene",
    "mott_quality_trim",
    "normalize_format",
    "save_embl",
    "save_fasta",
    "save_genbank",
    "save_gff3",
    "save_nkl",
    "save_opencloning",
    "save_sequence",
    "save_sequences",
    "save_snapgene",
    "sequence_record_to_sgff",
    "sgff_to_sequence_record",
]
