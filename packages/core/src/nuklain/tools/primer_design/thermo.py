"""Nearest-neighbor DNA thermodynamics, salt corrections, and Primer3 QC helpers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import io
import math
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from primer3.thermoanalysis import ThermoAnalysis
from pydantic import BaseModel, Field

from nuklain.model.intervals import reverse_complement
from nuklain.resources import resolve_config_file

TmMethod = Literal["santalucia1998", "breslauer1986"]
SaltCorrection = Literal["owczarzy2004", "owczarzy2008", "santalucia1998"]
OligoVendor = Literal["IDT", "Eurofins", "Microsynth", "Twist"]

_POLYMERASES_REL_PATH = Path("configs") / "cloning_standards" / "polymerases.toml"
_GAS_CONSTANT_CAL = 1.9872

# SantaLucia (1998) unified DNA nearest-neighbor parameters: (deltaH kcal/mol, deltaS cal/(mol*K))
SANTALUCIA_1998_NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2),
    "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),
    "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),
    "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),
    "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),
    "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
    "CC": (-8.0, -19.9),
}
_INIT_GC: tuple[float, float] = (0.1, -2.8)
_INIT_AT: tuple[float, float] = (2.3, 4.1)
_SYM_PENALTY: tuple[float, float] = (0.0, -1.4)

_STRICT_DNA = frozenset("ACGT")


class PolymerasePreset(BaseModel):
    """Buffer, concentration, extension rate, cycling, and Tm preset for a PCR polymerase."""

    name: str
    na_mm: float = Field(ge=0.0)
    mg_mm: float = Field(ge=0.0)
    dntp_mm: float = Field(ge=0.0)
    primer_conc_nm: float = Field(gt=0.0)
    extension_sec_per_kb: float = Field(gt=0.0)
    adds_3prime_a: bool = False
    default_target_tm: float = Field(gt=0.0, le=100.0)
    denat_temp_c: float = Field(default=98.0, gt=0.0, le=105.0)
    initial_denat_sec: int = Field(default=30, ge=0)
    cycle_denat_sec: int = Field(default=10, ge=1)
    extension_temp_c: float = Field(default=72.0, gt=0.0, le=90.0)
    final_extension_min: float = Field(default=2.0, ge=0.0)
    ta_rule: str = Field(default="neb_q5_lower_plus_3_cap_72")
    default_dmso_pct: float = Field(default=0.0, ge=0.0, le=20.0)
    fidelity_relative_taq: float = Field(default=1.0, gt=0.0)


def compute_recommended_ta(
    tm_a: float,
    tm_b: float,
    preset: PolymerasePreset,
    *,
    dmso_pct: float = 0.0,
) -> float:
    """Compute polymerase-specific annealing temperature (C) with -0.6 C / % DMSO shift."""
    low_tm = min(tm_a, tm_b)
    dmso_shift = max(0.0, float(dmso_pct)) * 0.6
    rule = (preset.ta_rule or "").strip().lower()
    if rule in {"neb_q5_lower_plus_3_cap_72", "phusion_lower_plus_3_cap_72"}:
        raw_ta = min(72.0, low_tm + 3.0) - dmso_shift
    elif rule in {"platinum_ii_universal_60", "universal_60"}:
        raw_ta = 60.0 - dmso_shift
    elif rule == "taq_lower_minus_5":
        raw_ta = (low_tm - 5.0) - dmso_shift
    elif not preset.adds_3prime_a:
        raw_ta = min(72.0, low_tm + 3.0) - dmso_shift
    else:
        raw_ta = (low_tm - 5.0) - dmso_shift
    return round(max(40.0, min(75.0, raw_ta)), 2)


def build_oligo_order_sheet(
    oligos: Sequence[Mapping[str, Any]],
    *,
    vendor: OligoVendor = "IDT",
    purification_threshold_nt: int = 60,
    phosphorylated: bool = False,
    delimiter: str = "\t",
) -> tuple[list[dict[str, Any]], str]:
    """Format vendor-ready oligo order rows + TSV/CSV text flagging >60 nt synthesis tiers."""
    vendor_defaults: dict[OligoVendor, tuple[str, str]] = {
        "IDT": ("25nm", "STD"),
        "Eurofins": ("10nmol", "Desalted"),
        "Microsynth": ("20nmol", "Desalted"),
        "Twist": ("50nmol", "Desalted"),
    }
    scale_std, pur_std = vendor_defaults.get(vendor, ("25nm", "STD"))
    rows: list[dict[str, Any]] = []
    for item in oligos:
        name = str(item.get("name") or item.get("id") or "oligo").strip()
        seq = _clean_dna(str(item.get("sequence") or ""))
        length_nt = len(seq)
        over_tier = length_nt > purification_threshold_nt
        if over_tier:
            pur = "Ultramer/PAGE" if vendor == "IDT" else "PAGE"
            scale = "4nmol" if (vendor == "IDT" and length_nt > 90) else "100nmol" if vendor == "IDT" else scale_std
            tier_warn = (
                f"Exceeds {purification_threshold_nt} nt ({length_nt} nt): requires PAGE/Ultramer synthesis tier."
            )
        else:
            pur = str(item.get("purification") or pur_std)
            scale = str(item.get("scale_nmol") or scale_std)
            tier_warn = ""
        base_note = str(item.get("notes") or "").strip()
        notes = "; ".join(p for p in (tier_warn, base_note) if p)
        mod5 = str(item.get("5prime_Mod") or item.get("mod_5prime") or ("5Phos" if phosphorylated else "None"))
        rows.append(
            {
                "Name": name,
                "Sequence_5_to_3": seq,
                "Length_nt": length_nt,
                "Scale_nmol": scale,
                "Purification": pur,
                "5prime_Mod": mod5,
                "Notes": notes,
                "Vendor": vendor,
                "Cost_Tier_Warning": over_tier,
            }
        )

    buf = io.StringIO()
    cols = ["Name", "Sequence_5_to_3", "Length_nt", "Scale_nmol", "Purification", "5prime_Mod", "Notes"]
    writer = csv.DictWriter(buf, fieldnames=cols, delimiter=delimiter, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return rows, buf.getvalue()


@dataclass(frozen=True)
class SecondaryStructureResult:
    """Thermodynamic hairpin, homodimer, heterodimer, or 3' end stability metrics."""

    structure_found: bool
    tm: float
    dg_kcal: float
    dh_kcal: float
    ds_cal_k: float


@dataclass(frozen=True)
class PrimerThermoProfile:
    """Combined GC, melting temperature, and secondary-structure QC profile for a primer."""

    gc_percent: float
    gc_clamp: bool
    binding_tm: float
    full_tm: float
    hairpin_tm: float
    hairpin_dg: float
    homodimer_tm: float
    homodimer_dg: float
    end_stability_dg: float


def _load_toml_file(path: Path) -> dict[str, object]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    return dict(data)


def load_polymerase_presets(workspace_root: Path | None = None) -> dict[str, PolymerasePreset]:
    """Load polymerase presets checking base config (`repo`/`_data`) then `(workspace_root / rel)`."""
    merged_raw: dict[str, dict[str, object]] = {}
    candidates: list[Path] = []
    base_cfg = resolve_config_file(_POLYMERASES_REL_PATH)
    if base_cfg is not None:
        candidates.append(base_cfg.resolve())
    if workspace_root is not None:
        ws_candidate = (workspace_root.resolve() / _POLYMERASES_REL_PATH).resolve()
        if ws_candidate not in candidates:
            candidates.append(ws_candidate)

    for path in candidates:
        if not path.is_file():
            continue
        parsed = _load_toml_file(path)
        for key, value in parsed.items():
            if isinstance(value, dict):
                merged_raw[key] = dict(value)

    presets: dict[str, PolymerasePreset] = {}
    for name, raw in merged_raw.items():
        presets[name] = PolymerasePreset.model_validate({"name": name, **raw})
    return presets


def load_polymerase_preset(name: str, workspace_root: Path | None = None) -> PolymerasePreset:
    """Resolve a named polymerase preset from `polymerases.toml` (case-insensitive fallback)."""
    presets = load_polymerase_presets(workspace_root=workspace_root)
    if name in presets:
        return presets[name]
    lower_map = {k.lower(): v for k, v in presets.items()}
    key = name.strip().lower().replace(" ", "_").replace("-", "_")
    if key in lower_map:
        return lower_map[key]
    available = ", ".join(sorted(presets))
    raise ValueError(f"Unknown polymerase preset {name!r}. Available presets: {available}.")


def _clean_dna(seq: str) -> str:
    return "".join(seq.split()).upper().replace("U", "T")


def calc_gc_percent(seq: str) -> float:
    """Compute exact GC percentage in [0.0, 100.0] over unambiguous/all bases."""
    clean = _clean_dna(seq)
    if not clean:
        return 0.0
    gc = sum(1 for ch in clean if ch in ("G", "C"))
    return round(100.0 * gc / len(clean), 2)


def is_self_complementary(seq: str) -> bool:
    """Return True if `seq` equals its own reverse complement."""
    clean = _clean_dna(seq)
    return bool(clean) and clean == reverse_complement(clean)


def calc_santalucia_1998_dh_ds(seq: str) -> tuple[float, float]:
    """Compute SantaLucia (1998) unified NN enthalpy (kcal/mol) and entropy (cal/mol/K)."""
    clean = _clean_dna(seq)
    if len(clean) < 2:
        return 0.0, 0.0
    if not set(clean) <= _STRICT_DNA:
        raise ValueError(f"Non-ACGT nucleotide present in sequence {clean!r}.")

    dh = 0.0
    ds = 0.0
    for idx in range(len(clean) - 1):
        step_dh, step_ds = SANTALUCIA_1998_NN[clean[idx : idx + 2]]
        dh += step_dh
        ds += step_ds

    for terminal in (clean[0], clean[-1]):
        init_dh, init_ds = _INIT_GC if terminal in ("G", "C") else _INIT_AT
        dh += init_dh
        ds += init_ds

    if is_self_complementary(clean):
        dh += _SYM_PENALTY[0]
        ds += _SYM_PENALTY[1]

    return dh, ds


def calc_von_ahsen_na_eq_mm(na_mm: float, mg_mm: float, dntp_mm: float) -> float:
    """Convert `[Na+]` and chelated `[Mg2+]` into effective monovalent `[Na_eq]` in mM."""
    free_mg = max(0.0, mg_mm - dntp_mm)
    return na_mm + (120.0 * math.sqrt(free_mg) if free_mg > 0.0 else 0.0)


def _calc_free_mg_molar(mg_mm: float, dntp_mm: float) -> float:
    """Solve quadratic equilibrium `[Mg2+]_free` in molar with `K_a = 3e4 M^-1` (Owczarzy 2008)."""
    mg_m = max(0.0, mg_mm) * 1e-3
    if mg_m == 0.0 or dntp_mm <= 0.0:
        return mg_m
    dntp_m = dntp_mm * 1e-3
    ka = 3.0e4
    disc = (ka * dntp_m - ka * mg_m + 1.0) ** 2 + 4.0 * ka * mg_m
    free_mg = (-(ka * dntp_m - ka * mg_m + 1.0) + math.sqrt(disc)) / (2.0 * ka)
    return max(0.0, free_mg)


def calc_tm_pure_nn(
    seq: str,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    salt_correction: SaltCorrection = "owczarzy2008",
) -> float:
    """Reference pure-Python SantaLucia (1998) + Owczarzy (2004/2008) Tm calculator (degrees C)."""
    clean = _clean_dna(seq)
    if len(clean) < 2:
        return 0.0
    dh_kcal, ds_cal = calc_santalucia_1998_dh_ds(clean)
    dh_cal = dh_kcal * 1000.0

    ct_m = primer_conc_nm * 1e-9
    denom_factor = 1.0 if is_self_complementary(clean) else 4.0
    eff_c = ct_m / denom_factor
    n = len(clean)
    gc_frac = sum(1 for ch in clean if ch in ("G", "C")) / float(n)

    if salt_correction == "santalucia1998":
        na_eq_m = calc_von_ahsen_na_eq_mm(na_mm, mg_mm, dntp_mm) * 1e-3
        if na_eq_m <= 0.0:
            raise ValueError("Total effective monovalent ion concentration must be > 0.")
        ds_corr = ds_cal + 0.368 * (n - 1) * math.log(na_eq_m)
        tm_k = dh_cal / (ds_corr + _GAS_CONSTANT_CAL * math.log(eff_c))
        return tm_k - 273.15

    # Baseline 1 M Na+ melting temperature
    tm_1m_inv = (ds_cal + _GAS_CONSTANT_CAL * math.log(eff_c)) / dh_cal

    if salt_correction == "owczarzy2004":
        na_eq_m = calc_von_ahsen_na_eq_mm(na_mm, mg_mm, dntp_mm) * 1e-3
        if na_eq_m <= 0.0:
            raise ValueError("Total effective ion concentration must be > 0.")
        ln_na = math.log(na_eq_m)
        corr = (4.29 * gc_frac - 3.95) * 1e-5 * ln_na + 9.40e-6 * (ln_na**2)
        return (1.0 / (tm_1m_inv + corr)) - 273.15

    # Owczarzy et al. (2008) divalent Mg2+ / monovalent decision tree
    mon_m = max(0.0, na_mm) * 1e-3
    mg_free = _calc_free_mg_molar(mg_mm, dntp_mm)
    if mg_free <= 0.0:
        if mon_m <= 0.0:
            raise ValueError("Total effective ion concentration must be > 0.")
        ln_na = math.log(mon_m)
        corr = (4.29 * gc_frac - 3.95) * 1e-5 * ln_na + 9.40e-6 * (ln_na**2)
        return (1.0 / (tm_1m_inv + corr)) - 273.15

    a, b, c, d = 3.92, -0.911, 6.26, 1.42
    e, f, g = -48.2, 52.5, 8.31
    if mon_m > 0.0:
        ratio = math.sqrt(mg_free) / mon_m
        if ratio < 0.22:
            ln_na = math.log(mon_m)
            corr = (4.29 * gc_frac - 3.95) * 1e-5 * ln_na + 9.40e-6 * (ln_na**2)
            return (1.0 / (tm_1m_inv + corr)) - 273.15
        if ratio < 6.0:
            ln_mon = math.log(mon_m)
            a = 3.92 * (0.843 - 0.352 * math.sqrt(mon_m) * ln_mon)
            d = 1.42 * (1.279 - 4.03e-3 * ln_mon - 8.03e-3 * (ln_mon**2))
            g = 8.31 * (0.486 - 0.258 * ln_mon + 5.25e-3 * (ln_mon**3))

    ln_mg = math.log(mg_free)
    corr = (
        a
        + b * ln_mg
        + gc_frac * (c + d * ln_mg)
        + (1.0 / (2.0 * (n - 1))) * (e + f * ln_mg + g * (ln_mg**2))
    ) * 1e-5
    return (1.0 / (tm_1m_inv + corr)) - 273.15


def _make_thermo_analyzer(
    *,
    na_mm: float,
    mg_mm: float,
    dntp_mm: float,
    primer_conc_nm: float,
    tm_method: TmMethod = "santalucia1998",
    salt_correction: SaltCorrection = "owczarzy2008",
    temp_c: float = 37.0,
) -> ThermoAnalysis:
    p3_tm = "santalucia" if tm_method == "santalucia1998" else "breslauer"
    p3_salt = "santalucia" if salt_correction == "santalucia1998" else "owczarzy"
    return ThermoAnalysis(
        mv_conc=float(na_mm),
        dv_conc=float(mg_mm),
        dntp_conc=float(dntp_mm),
        dna_conc=float(primer_conc_nm),
        temp_c=float(temp_c),
        tm_method=p3_tm,
        salt_correction_method=p3_salt,
    )


def _deambiguate_dna(seq: str) -> str:
    """Deterministically normalize ambiguous IUPAC bases for fallback Tm estimation."""
    mapping = {
        "R": "A",
        "Y": "C",
        "S": "G",
        "W": "A",
        "K": "G",
        "M": "A",
        "B": "C",
        "D": "A",
        "H": "A",
        "V": "A",
        "N": "A",
    }
    return "".join(mapping.get(ch, ch) for ch in seq)


def calc_tm(
    seq: str,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    tm_method: TmMethod = "santalucia1998",
    salt_correction: SaltCorrection = "owczarzy2008",
) -> float:
    """Compute primer melting temperature (C) via Primer3 + SantaLucia/Owczarzy models."""
    clean = _clean_dna(seq)
    if len(clean) < 2:
        return 0.0
    if not set(clean) <= _STRICT_DNA:
        clean = _deambiguate_dna(clean)

    if salt_correction == "owczarzy2004":
        na_eq = calc_von_ahsen_na_eq_mm(na_mm, mg_mm, dntp_mm)
        if na_eq <= 0.0:
            raise ValueError("Total effective ion concentration must be > 0 for `owczarzy2004`.")
        analyzer = _make_thermo_analyzer(
            na_mm=na_eq,
            mg_mm=0.0,
            dntp_mm=0.0,
            primer_conc_nm=primer_conc_nm,
            tm_method=tm_method,
            salt_correction="owczarzy2004",
        )
        val = float(analyzer.calc_tm(clean))
        return round(val, 2)

    if salt_correction == "owczarzy2008" and na_mm <= 0.0 and mg_mm <= 0.0:
        raise ValueError("At least one of `na_mm` or `mg_mm` must be > 0.")

    analyzer = _make_thermo_analyzer(
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method=tm_method,
        salt_correction=salt_correction,
    )
    val = float(analyzer.calc_tm(clean))
    return round(val, 2)


def _to_struct_result(res: object) -> SecondaryStructureResult:
    found = bool(getattr(res, "structure_found", False))
    tm = float(getattr(res, "tm", 0.0)) if found else 0.0
    dg_kcal = float(getattr(res, "dg", 0.0)) / 1000.0 if found else 0.0
    dh_kcal = float(getattr(res, "dh", 0.0)) / 1000.0 if found else 0.0
    ds_cal = float(getattr(res, "ds", 0.0)) if found else 0.0
    return SecondaryStructureResult(
        structure_found=found,
        tm=round(tm, 2),
        dg_kcal=round(dg_kcal, 2),
        dh_kcal=round(dh_kcal, 2),
        ds_cal_k=round(ds_cal, 2),
    )


def _clamp_60_windows(seq: str) -> list[str]:
    clean = _clean_dna(seq)
    if len(clean) <= 60:
        return [clean]
    windows = [clean[-60:]]
    if clean[:60] != windows[0]:
        windows.append(clean[:60])
    return windows


def calc_hairpin(
    seq: str,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    temp_c: float = 37.0,
) -> SecondaryStructureResult:
    """Calculate intramolecular hairpin stability using Primer3 Thal."""
    clean = _clean_dna(seq)
    if len(clean) < 4:
        return SecondaryStructureResult(False, 0.0, 0.0, 0.0, 0.0)
    analyzer = _make_thermo_analyzer(
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        temp_c=temp_c,
    )
    results: list[SecondaryStructureResult] = []
    for win in _clamp_60_windows(clean):
        raw = analyzer.calc_hairpin(win).check_exc()
        results.append(_to_struct_result(raw))
    return min(results, key=lambda r: (r.dg_kcal, -r.tm))


def calc_homodimer(
    seq: str,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    temp_c: float = 37.0,
) -> SecondaryStructureResult:
    """Calculate primer homodimer stability using Primer3 Thal."""
    clean = _clean_dna(seq)
    if len(clean) < 2:
        return SecondaryStructureResult(False, 0.0, 0.0, 0.0, 0.0)
    analyzer = _make_thermo_analyzer(
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        temp_c=temp_c,
    )
    results: list[SecondaryStructureResult] = []
    for win in _clamp_60_windows(clean):
        raw = analyzer.calc_homodimer(win).check_exc()
        results.append(_to_struct_result(raw))
    return min(results, key=lambda r: (r.dg_kcal, -r.tm))


def calc_heterodimer(
    seq1: str,
    seq2: str,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    temp_c: float = 37.0,
) -> SecondaryStructureResult:
    """Calculate forward/reverse primer heterodimer stability using Primer3 Thal."""
    c1 = _clean_dna(seq1)
    c2 = _clean_dna(seq2)
    if len(c1) < 2 or len(c2) < 2:
        return SecondaryStructureResult(False, 0.0, 0.0, 0.0, 0.0)
    analyzer = _make_thermo_analyzer(
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        temp_c=temp_c,
    )
    # Primer3 requires at least one sequence <= 60 bp.
    if len(c1) > 60 and len(c2) > 60:
        candidates = [(c1[-60:], c2[-60:]), (c1[:60], c2[-60:]), (c1[-60:], c2[:60])]
    else:
        candidates = [(c1, c2)]
    results = [
        _to_struct_result(analyzer.calc_heterodimer(a, b).check_exc()) for a, b in candidates
    ]
    return min(results, key=lambda r: (r.dg_kcal, -r.tm))


def calc_end_stability(
    seq1: str,
    seq2: str | None = None,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    temp_c: float = 37.0,
) -> SecondaryStructureResult:
    """Calculate 3'-end hybridization stability of `seq1` against `seq2` (or its 3' 5-mer complement)."""
    c1 = _clean_dna(seq1)
    if len(c1) < 2:
        return SecondaryStructureResult(False, 0.0, 0.0, 0.0, 0.0)
    target = _clean_dna(seq2) if seq2 is not None else reverse_complement(c1[-min(5, len(c1)) :])
    if len(c1) > 60 and len(target) > 60:
        c1 = c1[-60:]
        target = target[-60:]
    analyzer = _make_thermo_analyzer(
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        temp_c=temp_c,
    )
    raw = analyzer.calc_end_stability(c1, target).check_exc()
    return _to_struct_result(raw)


def evaluate_primer_thermo(
    full_seq: str,
    binding_seq: str,
    *,
    na_mm: float = 50.0,
    mg_mm: float = 2.0,
    dntp_mm: float = 0.2,
    primer_conc_nm: float = 500.0,
    tm_method: TmMethod = "santalucia1998",
    salt_correction: SaltCorrection = "owczarzy2008",
) -> PrimerThermoProfile:
    """Evaluate binding/full Tm, GC%, 3' GC clamp, hairpin, homodimer, and 3' end stability."""
    clean_full = _clean_dna(full_seq)
    clean_bind = _clean_dna(binding_seq)
    binding_tm = calc_tm(
        clean_bind,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method=tm_method,
        salt_correction=salt_correction,
    )
    full_tm = (
        binding_tm
        if clean_full == clean_bind
        else calc_tm(
            clean_full,
            na_mm=na_mm,
            mg_mm=mg_mm,
            dntp_mm=dntp_mm,
            primer_conc_nm=primer_conc_nm,
            tm_method=tm_method,
            salt_correction=salt_correction,
        )
    )
    hp = calc_hairpin(
        clean_full,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
    )
    homo = calc_homodimer(
        clean_full,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
    )
    end_stab = calc_end_stability(
        clean_bind,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
    )
    gc_clamp = bool(clean_full) and clean_full[-1] in ("G", "C")
    return PrimerThermoProfile(
        gc_percent=calc_gc_percent(clean_full),
        gc_clamp=gc_clamp,
        binding_tm=binding_tm,
        full_tm=full_tm,
        hairpin_tm=hp.tm,
        hairpin_dg=hp.dg_kcal,
        homodimer_tm=homo.tm,
        homodimer_dg=homo.dg_kcal,
        end_stability_dg=end_stab.dg_kcal,
    )
