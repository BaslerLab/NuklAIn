"""Pydantic input, settings, and output schemas for the `digest` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator, model_validator

from nuklain.model import SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings

ActorType = Literal["user", "agent", "pipeline"]
DigestAction = Literal["digest", "suggest_diagnostic"]
OverhangType = Literal["5prime", "3prime", "blunt"]
MethylationKind = Literal["", "dam", "dcm", "cpg"]
SortFragmentsBy = Literal["size", "position"]


class TerminalEnd(BaseModel):
    """Double-stranded DNA terminal overhang and 5'-phosphate metadata."""

    overhang_type: OverhangType = Field(
        default="blunt",
        description="Terminal overhang geometry: '5prime', '3prime', or 'blunt'.",
    )
    overhang_seq: str = Field(
        default="",
        description="5'->3' single-stranded overhang sequence (empty for blunt ends).",
    )
    phosphorylated: bool = Field(
        default=True,
        description="Whether the 5' terminus carries a 5'-phosphate required by DNA ligase.",
    )
    enzyme: str | None = Field(
        default=None,
        description="Optional enzyme name that generated this terminal end.",
    )

    @field_validator("overhang_seq")
    @classmethod
    def _clean_overhang_seq(cls, value: str) -> str:
        return "".join(value.split()).upper().replace("U", "T")


class EnzymeDefinition(BaseModel):
    """REBASE-compatible restriction enzyme cleavage and methylation specification."""

    name: str
    site: str
    cut_top: int
    cut_bottom: int
    overhang_type: OverhangType
    dam_blocked: bool = False
    dcm_blocked: bool = False
    cpg_blocked: bool = False
    methylation_required: MethylationKind = ""
    heat_inactivatable: bool = False
    heat_inactivation_temp_c: int = 0
    heat_inactivation_min: int = 0
    opt_temp_c: int = 37
    is_type_iis: bool = False
    rebase_notation: str = ""
    min_5prime_flank_bp: int = 2
    recommended_clamp_seq: str = "GCG"
    rcutsmart_activity_pct: int = 100
    compatible_cohesive_enzymes: list[str] = Field(default_factory=list)
    isoschizomers: list[str] = Field(default_factory=list)
    star_activity_notes: str = ""


class RestrictionCut(BaseModel):
    """Verified cleavage event on a DNA construct."""

    enzyme: str = Field(description="Restriction enzyme name.")
    strand: Strand = Field(description="Recognition strand (+1 or -1; +1 for palindromic sites).")
    site_start: int = Field(description="0-based recognition site start coordinate.")
    site_end: int = Field(description="0-based recognition site end coordinate (modulo length if circular).")
    top_cut: int = Field(description="0-based phosphodiester cut coordinate on the +1 top strand.")
    bot_cut: int = Field(description="0-based phosphodiester cut coordinate on the -1 bottom strand.")
    overhang_type: OverhangType = Field(description="Resulting overhang polarity ('5prime', '3prime', 'blunt').")
    overhang_seq: str = Field(default="", description="5'->3' top-frame sequence of the overhang segment.")


class BlockedSite(BaseModel):
    """Recognition site prevented from cleaving by methylation or terminal boundary constraints."""

    enzyme: str = Field(description="Restriction enzyme name.")
    strand: Strand = Field(description="Recognition strand (+1 or -1).")
    site_start: int = Field(description="0-based recognition site start coordinate.")
    site_end: int = Field(description="0-based recognition site end coordinate.")
    reason: str = Field(description="Deterministic biological reason preventing cleavage.")


class DigestFragment(BaseModel):
    """Single digested DNA fragment with terminal overhang metadata and full `SequenceRecord`."""

    fragment_index: int = Field(description="0-based fragment index in the ordered output list.")
    id: str = Field(description="Deterministic fragment identifier.")
    name: str = Field(description="Human-readable fragment name.")
    length: int = Field(description="Fragment top-strand length in bp.")
    sequence: str = Field(description="5'->3' top-strand DNA sequence of the fragment.")
    start: int = Field(description="0-based start coordinate on the parent construct.")
    end: int = Field(description="0-based end coordinate on the parent construct.")
    wraps_origin: bool = Field(
        default=False,
        description="True when the fragment spans position 0 of a circular parent construct.",
    )
    left_enzyme: str | None = Field(default=None, description="Enzyme generating the left end, if cut.")
    right_enzyme: str | None = Field(default=None, description="Enzyme generating the right end, if cut.")
    left_end: TerminalEnd = Field(description="Left terminal overhang and 5'-phosphate metadata.")
    right_end: TerminalEnd = Field(description="Right terminal overhang and 5'-phosphate metadata.")
    rf: float = Field(description="Predicted Helling/Southern relative electrophoretic mobility (0.04..0.96).")
    record: SequenceRecord = Field(
        description="Materialized SequenceRecord carrying features, terminal end metadata, and History DAG.",
    )


class GelBandPrediction(BaseModel):
    """Predicted agarose gel band position and intensity under Helling/Southern log mobility."""

    fragment_id: str = Field(description="Band or marker identifier.")
    size_bp: int = Field(description="DNA fragment length in bp.")
    rf: float = Field(description="Normalized relative migration distance (0.04..0.96, larger = faster).")
    relative_mobility: float = Field(description="Alias of `rf` compatible with `render_figure` gel lanes.")
    log10_bp: float = Field(description="Base-10 logarithm of fragment size in bp.")
    intensity: float = Field(description="Mass-normalized fluorescent band intensity in (0, 1].")
    ladder_bracket: str = Field(description="Bracketing marker sizes from the selected DNA ladder.")


class DiagnosticDigestOption(BaseModel):
    """Ranked diagnostic restriction digest differentiating positive clone from negative controls."""

    rank: int = Field(description="1-based deterministic rank.")
    enzymes: list[str] = Field(description="Single or double enzyme combination.")
    score: float = Field(description="Composite diagnostic discriminability score.")
    min_band_bp: int = Field(description="Smallest predicted fragment band across positive and control digests.")
    min_separation_ratio: float = Field(description="Minimum pairwise size ratio (>1.0) between adjacent bands.")
    min_delta_vs_controls_bp: int = Field(
        description="Smallest distinctive fragment-size difference vs supplied parental/isomer/uncut controls."
    )
    buffer_compatible: bool = Field(description="True if all enzymes share high activity in rCutSmart and compatible temp.")
    opt_temps_c: list[int] = Field(default_factory=list, description="Optimal digestion temperatures per enzyme.")
    recommended_temp_c: int = Field(default=37, description="Recommended reaction incubation temperature (C).")
    expected_bands_positive: list[int] = Field(default_factory=list, description="Sorted positive clone digest bands (bp).")
    control_bands: dict[str, list[int]] = Field(
        default_factory=dict,
        description="Control lane fragment sizes keyed by control label (`uncut`, `parental`, `wrong_orientation`).",
    )
    gel_lanes: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Pre-populated virtual gel lanes (Ladder, Uncut, Controls, Positive) for gel_viewer.",
    )
    rationale: str = Field(default="", description="Human-readable diagnostic summary.")


class InputModel(BaseModel):
    """Inputs accepted by `digest` for restriction digestion and diagnostic digest planning."""

    action: DigestAction = Field(
        default="digest",
        description="Execution mode: 'digest' (standard digestion) or 'suggest_diagnostic' (control-aware ranker).",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory DNA SequenceRecord to digest (optional when `input_path` or `sequence` is provided).",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to input DNA sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    output_dir: Path | None = Field(
        default=None,
        description="Optional directory where each fragment is saved as an individual `.nkl` file.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional output file path (.json, .tsv, .csv, .fa, .gb, .embl, or .nkl).",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw DNA sequence string when `record` and `input_path` are omitted.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear').",
    )
    enzymes: list[str] = Field(
        default_factory=list,
        description=(
            "Restriction enzyme name(s) from the active catalog, 'all' to use every catalog enzyme, "
            "or inline specs `Name:SITE:cut_top:cut_bottom`. Optional when `enzyme_set`, `enzyme_list_path`, "
            "or `action='suggest_diagnostic'` is set."
        ),
    )
    enzyme_set: str | None = Field(
        default=None,
        description="Optional curated `.txt` enzyme set ID (e.g. 'standard_cloning', 'mcs_polylinker', 'golden_gate_type_iis').",
    )
    enzyme_list_path: Path | None = Field(
        default=None,
        description="Optional workspace-relative path to a plain-text `.txt` restriction enzyme list.",
    )
    parental_records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Parental or empty-vector negative control SequenceRecords for `action='suggest_diagnostic'`.",
    )
    parental_paths: list[Path] = Field(
        default_factory=list,
        description="Optional file paths for parental/empty-vector negative controls.",
    )
    wrong_orientation_record: SequenceRecord | None = Field(
        default=None,
        description="Optional wrong-orientation ligation isomer SequenceRecord for `action='suggest_diagnostic'`.",
    )
    include_uncut: bool = Field(
        default=True,
        description="Include uncut reference lane in `suggest_diagnostic` gel predictions.",
    )
    min_band_bp: int = Field(
        default=180,
        ge=20,
        le=5000,
        description="Minimum comfortably resolvable agarose band size (bp) for `suggest_diagnostic`.",
    )
    min_separation_ratio: float = Field(
        default=1.25,
        ge=1.05,
        le=5.0,
        description="Minimum preferred ratio between adjacent bands in `suggest_diagnostic`.",
    )
    max_enzymes_per_combo: int = Field(
        default=2,
        ge=1,
        le=3,
        description="Maximum enzymes per candidate digest combination in `suggest_diagnostic`.",
    )
    top_n: int = Field(
        default=5,
        ge=1,
        le=20,
        description="Maximum ranked diagnostic digest combinations returned.",
    )
    product_prefix: str | None = Field(
        default=None,
        description="Optional fragment ID prefix (defaults to source record ID).",
    )
    product_id: str | None = Field(
        default=None,
        description="Optional alias for `product_prefix` accepted for agent compatibility.",
    )
    fwd_primer: str | None = Field(
        default=None,
        description="Ignored compatibility parameter if passed from an upstream PCR step.",
    )
    rev_primer: str | None = Field(
        default=None,
        description="Ignored compatibility parameter if passed from an upstream PCR step.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded on the appended `HistoryNode(tool='digest', ...)`.",
    )

    @field_validator("enzymes", mode="before")
    @classmethod
    def _coerce_enzymes(cls, value: Any) -> list[str]:
        if value is None:
            return []
        if isinstance(value, str):
            parts = [p.strip() for p in value.split(",") if p.strip()]
            return parts
        if isinstance(value, list):
            out: list[str] = []
            for item in value:
                for part in str(item).split(","):
                    stripped = part.strip()
                    if stripped:
                        out.append(stripped)
            return out
        raise ValueError("`enzymes` must be a non-empty list of enzyme names or comma-separated string.")

    @model_validator(mode="after")
    def _check_action_requirements(self) -> InputModel:
        if (
            self.action == "digest"
            and not self.enzymes
            and not self.enzyme_set
            and self.enzyme_list_path is None
        ):
            raise ValueError("Provide at least one restriction enzyme in `enzymes`, `enzyme_set`, or `enzyme_list_path`.")
        return self


class SettingsModel(BaseToolSettings):
    """Enzyme catalog, methylation state, agarose gel parameters, and fragment output settings."""

    enzyme_catalog: str = Field(
        default="configs/enzymes/rebase_commercial.toml",
        description="Path or preset name ('rebase_commercial', 'lab_freezer_sample') for restriction enzymes.",
    )
    methylation_state: dict[str, bool] = Field(
        default_factory=lambda: {"dam": True, "dcm": True, "cpg": False},
        description="Host methylation profile (`dam`, `dcm`, `cpg` booleans) governing site blocking and DpnI.",
    )
    use_record_methylation: bool = Field(
        default=True,
        description="Overlay non-empty `record.current.methylation` entries onto `methylation_state`.",
    )
    gel_percent: float = Field(
        default=1.0,
        ge=0.3,
        le=4.0,
        description="Agarose gel concentration (% w/v) for Helling/Southern Rf migration prediction.",
    )
    ladder: str = Field(
        default="1kb_plus",
        description="Virtual gel DNA ladder ('1kb_plus', '1kb', '100bp', 'lambda_hindiii', or comma-separated bp).",
    )
    inherit_features: bool = Field(
        default=True,
        description="Remap and inherit overlapping parent features onto digested fragments.",
    )
    sort_by: SortFragmentsBy = Field(
        default="size",
        description="Ordering of output fragments: 'size' (largest first) or 'position' (5'->3' cut order).",
    )
    dephosphorylate: bool = Field(
        default=False,
        description="Simulate alkaline phosphatase (CIP/rSAP) removal of 5'-phosphates on digested ends.",
    )


class OutputModel(BaseModel):
    """Structured restriction digest and virtual agarose gel output."""

    record_id: str = Field(description="Digested input construct identifier.")
    topology: Topology = Field(description="Resolved input construct topology ('circular' or 'linear').")
    sequence_length: int = Field(description="Input DNA length in bp.")
    enzymes_used: list[str] = Field(description="Resolved list of enzymes scanned during digestion.")
    effective_methylation: dict[str, bool] = Field(
        description="Effective Dam, Dcm, and CpG methylation state applied to the digest.",
    )
    cut_count: int = Field(description="Number of productive DNA double-strand cleavage sites.")
    cuts: list[RestrictionCut] = Field(default_factory=list, description="Productive cleavage events.")
    blocked_sites: list[BlockedSite] = Field(
        default_factory=list,
        description="Candidate sites blocked by methylation rules or linear boundary constraints.",
    )
    fragments: list[DigestFragment] = Field(
        default_factory=list,
        description="Ordered digested DNA fragments with terminal overhang metadata and SequenceRecords.",
    )
    gel_percent: float = Field(description="Agarose gel percentage (% w/v) used for Rf calculation.")
    ladder: str = Field(description="DNA ladder preset or specification used for virtual gel calibration.")
    ladder_bands: list[GelBandPrediction] = Field(
        default_factory=list,
        description="Predicted Rf bands for the reference DNA ladder.",
    )
    gel_bands: list[GelBandPrediction] = Field(
        default_factory=list,
        description="Predicted Rf bands sorted from largest to smallest fragment.",
    )
    gel_lanes: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Virtual gel lanes compatible with `render_figure(view_mode='gel')`.",
    )
    diagnostic_suggestions: list[DiagnosticDigestOption] = Field(
        default_factory=list,
        description="Top-ranked diagnostic digest plans when `action='suggest_diagnostic'`.",
    )
    output_paths: list[Path] = Field(
        default_factory=list,
        description="Fragment `.nkl` paths written when `output_dir` was supplied.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Summary or sequence output path written when `output_path` was supplied.",
    )
    warnings: list[str] = Field(default_factory=list, description="Deterministic biological and QC warnings.")
