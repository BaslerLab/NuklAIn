"""Restriction enzyme catalog loader, IUPAC matcher, and Dam/Dcm/CpG methylation engine.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import re
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio import Restriction

from nuklain.model import Strand, Topology, reverse_complement
from nuklain.resources import resolve_config_dir, resolve_config_file
from nuklain.tools.digest.schema import (
    BlockedSite,
    EnzymeDefinition,
    OverhangType,
    RestrictionCut,
    TerminalEnd,
)

DEFAULT_CATALOG_REL = Path("configs") / "enzymes" / "rebase_commercial.toml"

_IUPAC_BASES: dict[str, frozenset[str]] = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "U": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}

VALID_DNA_CHARS: frozenset[str] = frozenset(_IUPAC_BASES.keys())


@dataclass(frozen=True)
class MethylationMap:
    """Positions of methylated base pairs (0-based indices) on a DNA construct."""

    dam: frozenset[int]
    dcm: frozenset[int]
    cpg: frozenset[int]


def _resolve_config_candidates(rel_or_name: str, workspace_root: Path | None) -> list[Path]:
    raw_path = Path(rel_or_name)
    candidates: list[Path] = []
    if raw_path.is_absolute():
        return [raw_path]

    rel_variants: list[Path] = [raw_path]
    if not rel_or_name.endswith(".toml") and "/" not in rel_or_name and "\\" not in rel_or_name:
        rel_variants.append(Path("configs") / "enzymes" / f"{rel_or_name}.toml")

    for rel in rel_variants:
        if workspace_root is not None:
            cand_ws = workspace_root.resolve() / rel
            if cand_ws not in candidates:
                candidates.append(cand_ws)
        resolved = resolve_config_file(rel, workspace_root=None)
        if resolved is not None and resolved not in candidates:
            candidates.append(resolved)
    return candidates


def _load_toml_dict(path: Path) -> dict[str, Any]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Enzyme catalog {path} must decode to a TOML table.")
    return dict(data)


def _extract_enzyme_entries(data: Mapping[str, Any]) -> dict[str, EnzymeDefinition]:
    enzymes_tbl = data.get("enzymes", data)
    out: dict[str, EnzymeDefinition] = {}
    if isinstance(enzymes_tbl, Mapping):
        for name, raw in enzymes_tbl.items():
            if not isinstance(raw, Mapping) or "site" not in raw:
                continue
            payload = dict(raw)
            payload["name"] = str(name)
            payload["site"] = str(payload["site"]).strip().upper().replace("U", "T")
            out[str(name)] = EnzymeDefinition.model_validate(payload)
    return out


def load_enzyme_catalog(
    catalog: str = "configs/enzymes/rebase_commercial.toml",
    *,
    workspace_root: Path | None = None,
) -> dict[str, EnzymeDefinition]:
    """Load restriction enzymes checking `(workspace_root / rel)` then `(repo_root / rel)`."""
    candidates = _resolve_config_candidates(catalog, workspace_root)
    chosen: Path | None = next((cand for cand in candidates if cand.is_file()), None)
    if chosen is None:
        raise FileNotFoundError(
            f"Enzyme catalog `{catalog}` not found in workspace or repository configs/."
        )

    data = _load_toml_dict(chosen)
    entries = _extract_enzyme_entries(data)
    if entries:
        return entries

    # Support subset files listing `enzyme_names = [...]` or `enzymes = [...]` referencing REBASE.
    subset_raw = data.get("enzyme_names") or data.get("enzymes")
    if isinstance(subset_raw, list):
        base_candidates = _resolve_config_candidates(str(DEFAULT_CATALOG_REL), workspace_root)
        base_path = next((cand for cand in base_candidates if cand.is_file()), None)
        if base_path is None:
            raise FileNotFoundError("Base `configs/enzymes/rebase_commercial.toml` not found.")
        base_entries = _extract_enzyme_entries(_load_toml_dict(base_path))
        by_lower = {k.lower(): k for k in base_entries}
        subset: dict[str, EnzymeDefinition] = {}
        for item in subset_raw:
            key = by_lower.get(str(item).strip().lower())
            if key is None:
                raise KeyError(f"Unknown enzyme `{item}` referenced in `{chosen}`.")
            subset[key] = base_entries[key]
        return subset

    raise ValueError(f"No valid enzyme entries found in `{chosen}`.")


_MERGED_CATALOG_CACHE: dict[str, tuple[str, list[dict[str, Any]]]] = {}


def _resolve_rebase_toml_path(workspace_root: Path | None = None) -> Path | None:
    candidates = _resolve_config_candidates(str(DEFAULT_CATALOG_REL), workspace_root)
    return next((cand for cand in candidates if cand.is_file()), None)


def _derive_overhang_seq(site: str, cut_top: int, cut_bottom: int) -> str:
    if cut_top == cut_bottom:
        return ""
    lo = min(cut_top, cut_bottom)
    hi = max(cut_top, cut_bottom)
    return "".join(site[i] if 0 <= i < len(site) else "N" for i in range(lo, hi))


def _default_clamp_for_flank(min_flank: int, site: str) -> str:
    base_pool = ("GCAA", "CGCG", "ACTG", "TGCA", "ATAGTCAG")
    target = max(3, min_flank)
    for cand in base_pool:
        if len(cand) >= target and cand not in site and site not in (cand + site[: max(0, len(site) - 1)]):
            return cand
    pattern = "GCATCAGT"
    reps = (target + len(pattern) - 1) // len(pattern)
    return (pattern * reps)[:target]


def _bio_enzyme_to_dict(
    bio_enz: Any,
    comm_names: frozenset[str],
    curated: EnzymeDefinition | None = None,
) -> dict[str, Any]:
    name = str(bio_enz)
    if curated is not None:
        ov_seq = _derive_overhang_seq(curated.site, curated.cut_top, curated.cut_bottom)
        return {
            "name": curated.name,
            "site": curated.site,
            "cut_top": curated.cut_top,
            "cut_bottom": curated.cut_bottom,
            "overhang_type": curated.overhang_type,
            "overhang_seq": ov_seq,
            "is_type_iis": curated.is_type_iis,
            "is_common": True,
            "opt_temp_c": curated.opt_temp_c,
            "heat_inactivatable": curated.heat_inactivatable,
            "heat_inactivation_temp_c": curated.heat_inactivation_temp_c,
            "heat_inactivation_min": curated.heat_inactivation_min,
            "min_5prime_flank_bp": curated.min_5prime_flank_bp,
            "recommended_clamp_seq": curated.recommended_clamp_seq,
            "rcutsmart_activity_pct": curated.rcutsmart_activity_pct,
            "dam_blocked": curated.dam_blocked,
            "dcm_blocked": curated.dcm_blocked,
            "cpg_blocked": curated.cpg_blocked,
            "methylation_required": curated.methylation_required,
            "compatible_cohesive_enzymes": list(curated.compatible_cohesive_enzymes),
            "isoschizomers": list(curated.isoschizomers),
            "star_activity_notes": curated.star_activity_notes,
            "rebase_notation": curated.rebase_notation,
        }

    site = str(bio_enz.site).strip().upper().replace("U", "T")
    cut_top = int(bio_enz.fst5)
    cut_bottom = int(bio_enz.fst5 - bio_enz.ovhg)
    if bio_enz.is_blunt():
        ovhg_type: OverhangType = "blunt"
    elif bio_enz.is_5overhang():
        ovhg_type = "5prime"
    else:
        ovhg_type = "3prime"
    ov_seq = _derive_overhang_seq(site, cut_top, cut_bottom)
    is_type_iis = bool(cut_top < 0 or cut_bottom < 0 or cut_top > len(site) or cut_bottom > len(site))
    opt_temp_c = int(getattr(bio_enz, "opt_temp", 37) or 37)
    raw_inact = getattr(bio_enz, "inact_temp", None)
    inact_val = int(raw_inact) if raw_inact is not None else 0
    heat_inactivatable = inact_val > 0
    heat_inactivation_temp_c = inact_val if heat_inactivatable else 0
    heat_inactivation_min = 20 if heat_inactivatable else 0
    min_5prime_flank_bp = 3 if (is_type_iis or len(site) >= 8) else 2
    clamp_seq = _default_clamp_for_flank(min_5prime_flank_bp, site)
    methylable = bool(bio_enz.is_methylable())
    dam_blocked = methylable and ("GATC" in site)
    dcm_blocked = methylable and any(m in site for m in ("CCAGG", "CCTGG", "CCWGG"))
    cpg_blocked = methylable and ("CG" in site)
    isos = sorted(
        {
            str(iso)
            for iso in bio_enz.isoschizomers()
            if str(iso) in comm_names and str(iso) != name
        }
    )
    if ov_seq and set(ov_seq) <= {"A", "C", "G", "T"}:
        compat = sorted(
            {
                str(partner)
                for partner in bio_enz.compatible_end()
                if str(partner) in comm_names and str(partner) != name
            }
        )[:25]
    else:
        compat = []
    return {
        "name": name,
        "site": site,
        "cut_top": cut_top,
        "cut_bottom": cut_bottom,
        "overhang_type": ovhg_type,
        "overhang_seq": ov_seq,
        "is_type_iis": is_type_iis,
        "is_common": False,
        "opt_temp_c": opt_temp_c,
        "heat_inactivatable": heat_inactivatable,
        "heat_inactivation_temp_c": heat_inactivation_temp_c,
        "heat_inactivation_min": heat_inactivation_min,
        "min_5prime_flank_bp": min_5prime_flank_bp,
        "recommended_clamp_seq": clamp_seq,
        "rcutsmart_activity_pct": 100,
        "dam_blocked": dam_blocked,
        "dcm_blocked": dcm_blocked,
        "cpg_blocked": cpg_blocked,
        "methylation_required": "",
        "compatible_cohesive_enzymes": compat,
        "isoschizomers": isos,
        "star_activity_notes": "",
        "rebase_notation": str(bio_enz.elucidate()),
    }


def _build_merged_rebase_entries(workspace_root: Path | None = None) -> tuple[str, list[dict[str, Any]]]:
    toml_path = _resolve_rebase_toml_path(workspace_root)
    toml_text = toml_path.read_text(encoding="utf-8") if toml_path is not None else ""
    toml_hash = hashlib.sha256(toml_text.encode("utf-8")).hexdigest()
    cache_key = f"{toml_path or 'builtin'}:{toml_hash}"
    cached = _MERGED_CATALOG_CACHE.get(cache_key)
    if cached is not None:
        return cached

    curated_map: dict[str, EnzymeDefinition] = (
        _extract_enzyme_entries(tomllib.loads(toml_text)) if toml_text else {}
    )
    comm_enzymes = list(getattr(Restriction, "CommOnly", ()))
    comm_names = frozenset(str(e) for e in comm_enzymes)

    by_name: dict[str, dict[str, Any]] = {}
    for bio_enz in comm_enzymes:
        ename = str(bio_enz)
        by_name[ename] = _bio_enzyme_to_dict(bio_enz, comm_names, curated=curated_map.get(ename))

    # Preserve any extra curated enzymes from TOML not listed in Bio.Restriction.CommOnly
    for cname, cdef in curated_map.items():
        if cname not in by_name:
            by_name[cname] = _bio_enzyme_to_dict(None, comm_names, curated=cdef)

    entries = [by_name[k] for k in sorted(by_name)]
    digest_sha = hashlib.sha256(
        "\n".join(f"{e['name']}:{e['site']}:{e['cut_top']}:{e['cut_bottom']}" for e in entries).encode("utf-8")
    ).hexdigest()
    res = (digest_sha, entries)
    _MERGED_CATALOG_CACHE[cache_key] = res
    return res


def get_rebase_catalog_sha256(workspace_root: Path | None = None) -> str:
    """Return the deterministic SHA-256 fingerprint of the merged REBASE catalog."""
    sha, _ = _build_merged_rebase_entries(workspace_root=workspace_root)
    return sha


_ENZYME_SET_TOKEN_RE = re.compile(r"[^A-Za-z0-9_.\-]+")

_BUILTIN_SET_DESCRIPTIONS: dict[str, tuple[str, str]] = {
    "standard_cloning": ("Standard ~50 (47 Cloning Workhorses)", "Default curated cloning, MCS, blunt, Type IIS, and DpnI enzymes."),
    "mcs_polylinker": ("MCS Polylinker (18)", "Classical pUC/pET/pBAD multiple cloning site restriction enzymes."),
    "golden_gate_type_iis": ("Golden Gate Type IIS (10)", "Offset-cutting Type IIS enzymes for seamless modular cloning."),
    "blunt_cutters": ("Blunt Cutters (12)", "Blunt-end restriction enzymes for non-directional or linker cloning."),
    "rare_8_cutters": ("8-bp Rare Cutters (10)", "Rare >=8-bp recognition cutters for linearizing large constructs."),
}


def parse_enzyme_list_text(
    text: str,
    *,
    workspace_root: Path | None = None,
) -> tuple[list[str], list[str]]:
    """Parse newline/comma/whitespace `.txt` enzyme names against merged REBASE (~623)."""
    _, all_entries = _build_merged_rebase_entries(workspace_root=workspace_root)
    canonical_by_lower = {str(e["name"]).lower(): str(e["name"]) for e in all_entries}
    resolved: list[str] = []
    unknown: list[str] = []
    seen_resolved: set[str] = set()
    seen_unknown: set[str] = set()

    for raw_line in text.splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        for tok in _ENZYME_SET_TOKEN_RE.split(line):
            clean = tok.strip()
            if not clean:
                continue
            canon = canonical_by_lower.get(clean.lower())
            if canon is not None:
                if canon not in seen_resolved:
                    seen_resolved.add(canon)
                    resolved.append(canon)
            else:
                low = clean.lower()
                if low not in seen_unknown:
                    seen_unknown.add(low)
                    unknown.append(clean)
    return resolved, unknown


def _enzyme_set_search_dirs(workspace_root: Path | None = None) -> list[tuple[str, Path]]:
    dirs: list[tuple[str, Path]] = []
    builtin_sets = resolve_config_dir("configs/enzymes/sets", env_var=None)
    if builtin_sets is not None:
        dirs.append(("builtin", builtin_sets))
    if workspace_root is not None:
        ws = workspace_root.resolve()
        ws_sets = (ws / "configs" / "enzymes" / "sets").resolve()
        if all(p != ws_sets for _, p in dirs):
            dirs.append(("workspace", ws_sets))
        custom_dir = (ws / ".nuklain" / "enzyme_sets").resolve()
        dirs.append(("custom", custom_dir))
    return dirs


def discover_enzyme_sets(workspace_root: Path | None = None) -> list[dict[str, Any]]:
    """Discover bundled `configs/enzymes/sets/*.txt` and user `.nuklain/enzyme_sets/*.txt` lists."""
    discovered: dict[str, dict[str, Any]] = {}
    for source_kind, folder in _enzyme_set_search_dirs(workspace_root):
        if not folder.is_dir():
            continue
        for txt_path in sorted(folder.glob("*.txt")):
            set_id = txt_path.stem.strip()
            if not set_id:
                continue
            try:
                raw_text = txt_path.read_text(encoding="utf-8")
            except OSError:
                continue
            enzymes_list, unknown_list = parse_enzyme_list_text(raw_text, workspace_root=workspace_root)
            header_lines = [
                ln.lstrip("#").strip()
                for ln in raw_text.splitlines()[:4]
                if ln.strip().startswith("#") and "Developed with Google Antigravity" not in ln
            ]
            default_label, default_desc = _BUILTIN_SET_DESCRIPTIONS.get(
                set_id,
                (f"{set_id.replace('_', ' ').title()} ({len(enzymes_list)})", header_lines[0] if header_lines else "User enzyme list."),
            )
            rel_path = str(txt_path)
            if workspace_root is not None:
                try:
                    rel_path = txt_path.resolve().relative_to(workspace_root.resolve()).as_posix()
                except ValueError:
                    pass
            discovered[set_id] = {
                "id": set_id,
                "label": default_label,
                "description": default_desc,
                "source": source_kind,
                "count": len(enzymes_list),
                "enzymes": enzymes_list,
                "unknown_tokens": unknown_list,
                "path": rel_path,
            }

    order_hint = [
        "standard_cloning",
        "mcs_polylinker",
        "golden_gate_type_iis",
        "blunt_cutters",
        "rare_8_cutters",
    ]
    ordered: list[dict[str, Any]] = []
    for k in order_hint:
        if k in discovered:
            ordered.append(discovered.pop(k))
    for k in sorted(discovered):
        ordered.append(discovered[k])
    return ordered


def load_enzyme_set_names(
    set_id_or_path: str | Path,
    *,
    workspace_root: Path | None = None,
) -> list[str]:
    """Resolve canonical enzyme names from a `.txt` set ID or workspace/repo `.txt` file path."""
    raw_str = str(set_id_or_path).strip()
    if not raw_str:
        raise ValueError("Empty enzyme set identifier or file path.")

    cand_path = Path(raw_str)
    if cand_path.suffix.lower() == ".txt" or "/" in raw_str or "\\" in raw_str:
        resolved_candidates = _resolve_config_candidates(raw_str, workspace_root)
        if workspace_root is not None and not cand_path.is_absolute():
            resolved_candidates.insert(0, (workspace_root.resolve() / cand_path))
        chosen = next((p for p in resolved_candidates if p.is_file()), None)
        if chosen is None:
            raise FileNotFoundError(f"Enzyme list `.txt` file not found: `{raw_str}`")
        resolved, _unknown = parse_enzyme_list_text(
            chosen.read_text(encoding="utf-8"),
            workspace_root=workspace_root,
        )
        if not resolved:
            raise ValueError(f"Enzyme list file `{raw_str}` contains no valid REBASE enzyme names.")
        return resolved

    norm = raw_str.lower()
    if norm == "standard":
        norm = "standard_cloning"
    for item in discover_enzyme_sets(workspace_root=workspace_root):
        if str(item["id"]).lower() == norm:
            names = list(item["enzymes"])
            if not names:
                raise ValueError(f"Enzyme set `{raw_str}` contains no valid REBASE enzyme names.")
            return names
    raise ValueError(f"Unknown enzyme set `{raw_str}`.")


def get_merged_rebase_catalog(
    *,
    preset: str = "all",
    workspace_root: Path | None = None,
    enzyme_list_path: str | Path | None = None,
) -> list[dict[str, Any]]:
    """Return commercial REBASE enzymes (~623) or a filtered built-in / custom `.txt` enzyme subset."""
    _, entries = _build_merged_rebase_entries(workspace_root=workspace_root)
    if enzyme_list_path is not None:
        allow_order = load_enzyme_set_names(enzyme_list_path, workspace_root=workspace_root)
        by_name = {str(item["name"]): item for item in entries}
        return [dict(by_name[name]) for name in allow_order if name in by_name]

    norm = preset.strip().lower()
    if norm in {"all", "unique", "commercial", ""}:
        return [dict(item) for item in entries]
    if norm == "common":
        return [dict(item) for item in entries if bool(item.get("is_common"))]
    if norm in {"six_cutters", "6_cutter", "common_6"}:
        return [dict(item) for item in entries if len(str(item.get("site", ""))) == 6]
    if norm == "type_iis":
        return [dict(item) for item in entries if bool(item.get("is_type_iis"))]

    set_key = "standard_cloning" if norm == "standard" else norm
    sets_by_lower = {
        str(item["id"]).lower(): item
        for item in discover_enzyme_sets(workspace_root=workspace_root)
    }
    matched_set = sets_by_lower.get(set_key)
    if matched_set is not None:
        allow_names = list(matched_set["enzymes"])
        by_name = {str(item["name"]): item for item in entries}
        return [dict(by_name[name]) for name in allow_names if name in by_name]

    raise ValueError(
        f"Unknown enzyme catalog preset {preset!r}. "
        "Supported presets: 'standard_cloning', 'mcs_polylinker', 'golden_gate_type_iis', "
        "'blunt_cutters', 'rare_8_cutters', 'all', 'common', 'unique', 'six_cutters', 'type_iis'."
    )


def get_merged_rebase_entry(
    name: str,
    *,
    workspace_root: Path | None = None,
) -> dict[str, Any] | None:
    """Look up a single enzyme entry in the merged REBASE catalog (case-insensitive)."""
    _, entries = _build_merged_rebase_entries(workspace_root=workspace_root)
    target = name.strip().lower()
    for item in entries:
        if str(item["name"]).lower() == target:
            return dict(item)
    return None


def resolve_enzymes(
    specs: Sequence[str],
    *,
    catalog: str = "configs/enzymes/rebase_commercial.toml",
    workspace_root: Path | None = None,
) -> list[EnzymeDefinition]:
    """Resolve enzyme names, `'all'`, or inline specs `Name:SITE:cut_top:cut_bottom`."""
    use_rebase_fallback = catalog in {
        "configs/enzymes/rebase_commercial.toml",
        "rebase_commercial",
        "rebase_all",
        "rebase",
    }
    loaded = load_enzyme_catalog(
        "configs/enzymes/rebase_commercial.toml" if catalog in {"rebase_all", "rebase"} else catalog,
        workspace_root=workspace_root,
    )
    by_lower = {k.lower(): v for k, v in loaded.items()}
    merged_by_lower: dict[str, EnzymeDefinition] | None = None

    resolved: list[EnzymeDefinition] = []
    seen_names: set[str] = set()

    for raw in specs:
        cleaned = raw.strip()
        if not cleaned:
            continue
        if cleaned.lower() in {"all", "*"}:
            for key in sorted(loaded):
                if key not in seen_names:
                    seen_names.add(key)
                    resolved.append(loaded[key])
            continue

        if ":" in cleaned:
            parts = [p.strip() for p in cleaned.split(":")]
            if len(parts) not in {2, 4}:
                raise ValueError(
                    f"Inline enzyme spec `{cleaned}` must be `Name:SITE` or `Name:SITE:cut_top:cut_bottom`."
                )
            ename = parts[0]
            site = parts[1].upper().replace("U", "T")
            if not site or any(ch not in VALID_DNA_CHARS for ch in site):
                raise ValueError(f"Invalid IUPAC recognition site `{site}` for inline enzyme `{ename}`.")
            if len(parts) == 4:
                cut_top = int(parts[2])
                cut_bottom = int(parts[3])
            else:
                cut_top = len(site) // 2
                cut_bottom = len(site) // 2
            ovhg_type: OverhangType = (
                "5prime" if cut_top < cut_bottom else ("3prime" if cut_top > cut_bottom else "blunt")
            )
            enz = EnzymeDefinition(
                name=ename,
                site=site,
                cut_top=cut_top,
                cut_bottom=cut_bottom,
                overhang_type=ovhg_type,
                is_type_iis=(cut_top < 0 or cut_bottom < 0 or cut_top > len(site) or cut_bottom > len(site)),
            )
            if ename not in seen_names:
                seen_names.add(ename)
                resolved.append(enz)
            continue

        matched = by_lower.get(cleaned.lower())
        if matched is None and use_rebase_fallback:
            if merged_by_lower is None:
                merged_by_lower = {
                    str(item["name"]).lower(): EnzymeDefinition.model_validate(item)
                    for item in get_merged_rebase_catalog(preset="all", workspace_root=workspace_root)
                }
            matched = merged_by_lower.get(cleaned.lower())
        if matched is None:
            raise KeyError(
                f"Unknown restriction enzyme `{cleaned}` in catalog `{catalog}`."
            )
        if matched.name not in seen_names:
            seen_names.add(matched.name)
            resolved.append(matched)

    if not resolved:
        raise ValueError("No valid restriction enzymes resolved from input `enzymes`.")
    return resolved


def match_iupac_window(window: str, motif: str) -> bool:
    """Return True if every base in `window` is an IUPAC subset of `motif`."""
    for base, code in zip(window, motif, strict=True):
        allowed_base = _IUPAC_BASES.get(base)
        allowed_code = _IUPAC_BASES.get(code)
        if allowed_base is None or allowed_code is None or not (allowed_base <= allowed_code):
            return False
    return True


def _find_motif_starts(seq: str, motif: str, topology: Topology) -> list[int]:
    seq_len = len(seq)
    m = len(motif)
    if seq_len < m or m == 0:
        return []
    extended = seq + seq[: m - 1] if topology == "circular" else seq
    limit = seq_len if topology == "circular" else seq_len - m + 1
    return [pos for pos in range(limit) if match_iupac_window(extended[pos : pos + m], motif)]


def scan_methylation_positions(
    seq: str,
    topology: Topology,
    methylation_state: Mapping[str, bool],
) -> MethylationMap:
    """Locate methylated base positions for active Dam (`GATC`), Dcm (`CCWGG`), and CpG (`CG`)."""
    seq_len = len(seq)
    dam_pos: set[int] = set()
    dcm_pos: set[int] = set()
    cpg_pos: set[int] = set()

    if methylation_state.get("dam", False):
        for pos in _find_motif_starts(seq, "GATC", topology):
            dam_pos.add((pos + 1) % seq_len)
            dam_pos.add((pos + 2) % seq_len)

    if methylation_state.get("dcm", False):
        for pos in _find_motif_starts(seq, "CCWGG", topology):
            dcm_pos.add((pos + 1) % seq_len)
            dcm_pos.add((pos + 3) % seq_len)

    if methylation_state.get("cpg", False):
        for pos in _find_motif_starts(seq, "CG", topology):
            cpg_pos.add(pos % seq_len)
            cpg_pos.add((pos + 1) % seq_len)

    return MethylationMap(
        dam=frozenset(dam_pos),
        dcm=frozenset(dcm_pos),
        cpg=frozenset(cpg_pos),
    )


def _check_site_methylation(
    enz: EnzymeDefinition,
    site_start: int,
    site_len: int,
    seq_len: int,
    meth_map: MethylationMap,
    methylation_state: Mapping[str, bool],
) -> str | None:
    """Return blocking/requirement failure reason, or None if cleavage is permitted."""
    site_indices = frozenset((site_start + offset) % seq_len for offset in range(site_len))

    if enz.methylation_required == "dam":
        if not methylation_state.get("dam", False):
            return "Requires Dam methylation (dam=False)"
        # DpnI requires adenine methylation on its GATC recognition site.
        req_positions = frozenset(((site_start + 1) % seq_len, (site_start + 2) % seq_len))
        if not (req_positions <= meth_map.dam):
            return "Requires Dam methylation inside GATC site"

    if enz.dam_blocked and (site_indices & meth_map.dam):
        return "Blocked by overlapping Dam methylation (GATC)"
    if enz.dcm_blocked and (site_indices & meth_map.dcm):
        return "Blocked by overlapping Dcm methylation (CCWGG)"
    if enz.cpg_blocked and (site_indices & meth_map.cpg):
        return "Blocked by overlapping CpG methylation (CG)"
    return None


def scan_restriction_cuts(
    seq: str,
    topology: Topology,
    enzymes: Sequence[EnzymeDefinition],
    methylation_state: Mapping[str, bool],
) -> tuple[list[RestrictionCut], list[BlockedSite]]:
    """Scan `+1` and `-1` strands for productive restriction cuts and blocked sites."""
    seq_len = len(seq)
    if seq_len == 0:
        return [], []

    meth_map = scan_methylation_positions(seq, topology, methylation_state)
    cuts_by_coord: dict[tuple[int, int], RestrictionCut] = {}
    blocked: list[BlockedSite] = []
    seen_blocked: set[tuple[str, Strand, int, str]] = set()

    for enz in enzymes:
        m = len(enz.site)
        if m == 0 or seq_len < m:
            continue
        rc_site = reverse_complement(enz.site, "DNA")
        is_palindromic_motif = enz.site == rc_site

        strand_patterns: list[tuple[Strand, str]] = [(1, enz.site)]
        if not is_palindromic_motif or (enz.cut_top + enz.cut_bottom != m):
            strand_patterns.append((-1, rc_site))

        for strand, motif in strand_patterns:
            for pos in _find_motif_starts(seq, motif, topology):
                site_end = (pos + m) % seq_len if topology == "circular" else (pos + m)
                reason = _check_site_methylation(
                    enz, pos, m, seq_len, meth_map, methylation_state
                )
                if reason is not None:
                    b_key = (enz.name, strand, pos, reason)
                    if b_key not in seen_blocked:
                        seen_blocked.add(b_key)
                        blocked.append(
                            BlockedSite(
                                enzyme=enz.name,
                                strand=strand,
                                site_start=pos,
                                site_end=site_end,
                                reason=reason,
                            )
                        )
                    continue

                if strand == 1:
                    raw_top = pos + enz.cut_top
                    raw_bot = pos + enz.cut_bottom
                else:
                    raw_top = pos + m - enz.cut_bottom
                    raw_bot = pos + m - enz.cut_top

                if topology == "linear":
                    if not (0 < raw_top < seq_len and 0 < raw_bot < seq_len):
                        l_reason = "Cleavage site falls at or outside linear sequence boundary"
                        b_key = (enz.name, strand, pos, l_reason)
                        if b_key not in seen_blocked:
                            seen_blocked.add(b_key)
                            blocked.append(
                                BlockedSite(
                                    enzyme=enz.name,
                                    strand=strand,
                                    site_start=pos,
                                    site_end=site_end,
                                    reason=l_reason,
                                )
                            )
                        continue
                    top_cut = raw_top
                    bot_cut = raw_bot
                else:
                    top_cut = raw_top % seq_len
                    bot_cut = raw_bot % seq_len

                if raw_top < raw_bot:
                    ovhg_type: OverhangType = "5prime"
                    ovhg_seq = "".join(seq[i % seq_len] for i in range(raw_top, raw_bot))
                elif raw_top > raw_bot:
                    ovhg_type = "3prime"
                    ovhg_seq = "".join(seq[i % seq_len] for i in range(raw_bot, raw_top))
                else:
                    ovhg_type = "blunt"
                    ovhg_seq = ""

                coord_key = (top_cut, bot_cut)
                if coord_key not in cuts_by_coord:
                    cuts_by_coord[coord_key] = RestrictionCut(
                        enzyme=enz.name,
                        strand=strand,
                        site_start=pos,
                        site_end=site_end,
                        top_cut=top_cut,
                        bot_cut=bot_cut,
                        overhang_type=ovhg_type,
                        overhang_seq=ovhg_seq,
                    )

    cuts = sorted(cuts_by_coord.values(), key=lambda c: (c.top_cut, c.bot_cut, c.enzyme))
    blocked.sort(key=lambda b: (b.site_start, b.enzyme, b.strand))
    return cuts, blocked


def cut_terminal_ends(
    cut: RestrictionCut,
    *,
    phosphorylated: bool = True,
) -> tuple[TerminalEnd, TerminalEnd]:
    """Return `(left_frag_right_end, right_frag_left_end)` for a cleavage event.

    Each `TerminalEnd.overhang_seq` is oriented `5' -> 3'` on its protruding single strand.
    """
    if cut.overhang_type == "blunt" or not cut.overhang_seq:
        end = TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=phosphorylated, enzyme=cut.enzyme)
        return end, end.model_copy()

    if cut.overhang_type == "5prime":
        # Top strand overhangs on the right fragment (`cut.overhang_seq`),
        # bottom strand overhangs on the left fragment (`rc(cut.overhang_seq)`).
        left_frag_right = TerminalEnd(
            overhang_type="5prime",
            overhang_seq=reverse_complement(cut.overhang_seq, "DNA"),
            phosphorylated=phosphorylated,
            enzyme=cut.enzyme,
        )
        right_frag_left = TerminalEnd(
            overhang_type="5prime",
            overhang_seq=cut.overhang_seq,
            phosphorylated=phosphorylated,
            enzyme=cut.enzyme,
        )
        return left_frag_right, right_frag_left

    # 3prime:
    # Top strand overhangs on the left fragment (`cut.overhang_seq`),
    # bottom strand overhangs on the right fragment (`rc(cut.overhang_seq)`).
    left_frag_right = TerminalEnd(
        overhang_type="3prime",
        overhang_seq=cut.overhang_seq,
        phosphorylated=phosphorylated,
        enzyme=cut.enzyme,
    )
    right_frag_left = TerminalEnd(
        overhang_type="3prime",
        overhang_seq=reverse_complement(cut.overhang_seq, "DNA"),
        phosphorylated=phosphorylated,
        enzyme=cut.enzyme,
    )
    return left_frag_right, right_frag_left
