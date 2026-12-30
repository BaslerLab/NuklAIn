"""Reversible provenance DAG, <1 ms state checkout, and bench protocol export for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.history.dag import (
    StateDiff,
    apply_patch_fwd,
    apply_patch_rev,
    checkout_state,
    diff_ops,
    diff_states,
    record_operation,
)
from nuklain.history.protocol import (
    CloningProtocol,
    PedigreeEdge,
    PedigreeGraph,
    PedigreeNode,
    ProtocolStep,
    ProvenanceSpan,
    build_cloning_protocol,
    build_construct_pedigree,
    compute_ancestor_provenance_spans,
    export_cloning_protocol,
)

__all__ = [
    "CloningProtocol",
    "PedigreeEdge",
    "PedigreeGraph",
    "PedigreeNode",
    "ProtocolStep",
    "ProvenanceSpan",
    "StateDiff",
    "apply_patch_fwd",
    "apply_patch_rev",
    "build_cloning_protocol",
    "build_construct_pedigree",
    "checkout_state",
    "compute_ancestor_provenance_spans",
    "diff_ops",
    "diff_states",
    "export_cloning_protocol",
    "record_operation",
]
