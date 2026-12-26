"""Structural PDB parser with charge-centroid mapping and biochemical masking."""

from collections.abc import Mapping
from dataclasses import dataclass, field
from enum import StrEnum
from pathlib import Path
from types import MappingProxyType

import numpy as np
from numpy.typing import NDArray

from backend.core.chemistry import TITRATABLE_GROUPS, FloatArray, TitratableGroup

BoolArray = NDArray[np.bool_]

# Geometric masking thresholds (Angstroms)
DISULFIDE_CUTOFF_ANGSTROM: float = 2.2
METAL_COORDINATION_CUTOFF_ANGSTROM: float = 2.8

# Canonical point charges for common structural/catalytic protein metal ions
STRUCTURAL_METAL_CHARGES: Mapping[str, float] = MappingProxyType(
    {
        "ZN": 2.0,
        "CA": 2.0,
        "MG": 2.0,
        "FE": 2.0,
        "MN": 2.0,
        "CU": 2.0,
    }
)


class MaskReason(StrEnum):
    """Reason a titratable site is excluded from protonation titration."""

    NONE = "none"
    DISULFIDE = "disulfide"
    METAL_COORDINATED = "metal_coordinated"


@dataclass(frozen=True)
class ParsedResidue:
    """Immutable metadata and charge-centroid geometry for one titratable site."""

    chain_id: str
    res_seq: int
    insertion_code: str
    res_name: str
    group: TitratableGroup
    centroid: tuple[float, float, float]
    plddt: float
    mask_reason: MaskReason = MaskReason.NONE

    @property
    def is_titratable(self) -> bool:
        """Return True if the residue is free to titrate across pH shifts."""
        return self.mask_reason is MaskReason.NONE

    @property
    def residue_id(self) -> str:
        """Return a stable human-readable identifier (e.g., 'A:42:HIS')."""
        prefix = f"{self.chain_id}:" if self.chain_id else ""
        return f"{prefix}{self.res_seq}{self.insertion_code}:{self.res_name}"


@dataclass(frozen=True)
class MetalIon:
    """Immutable representation of a structural metal ion retained as a fixed charge."""

    element: str
    charge: float
    chain_id: str
    res_seq: int
    coord: tuple[float, float, float]


@dataclass(frozen=True)
class ParsedStructure:
    """Dual-view container: immutable residue metadata plus read-only NumPy arrays."""

    residues: tuple[ParsedResidue, ...]
    metals: tuple[MetalIon, ...]
    coords: FloatArray
    model_pkas: FloatArray
    is_acidic: BoolArray
    plddt: FloatArray
    is_titratable: BoolArray
    metal_coords: FloatArray
    metal_charges: FloatArray
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class _AtomRecord:
    coord: tuple[float, float, float]
    occupancy: float
    bfactor: float
    alt_loc: str


@dataclass
class _ResidueBuilder:
    res_name: str
    atoms: dict[str, _AtomRecord] = field(default_factory=dict)


@dataclass
class _CandidateSite:
    chain_id: str
    res_seq: int
    insertion_code: str
    res_name: str
    group: TitratableGroup
    centroid: tuple[float, float, float]
    atom_coords: tuple[tuple[float, float, float], ...]
    plddt: float
    mask_reason: MaskReason = MaskReason.NONE


def _should_replace_atom(existing: _AtomRecord, candidate: _AtomRecord) -> bool:
    """Deterministic altLoc resolution: blank > higher occupancy > lexicographic."""
    if existing.alt_loc == "":
        return False
    if candidate.alt_loc == "":
        return True
    if candidate.occupancy != existing.occupancy:
        return candidate.occupancy > existing.occupancy
    return candidate.alt_loc < existing.alt_loc


def _freeze_float_array(arr: FloatArray) -> FloatArray:
    arr.flags.writeable = False
    return arr


def _freeze_bool_array(arr: BoolArray) -> BoolArray:
    arr.flags.writeable = False
    return arr


def _resolve_metal_element(line: str, res_name: str) -> str | None:
    """Identify structural metal ions from HETATM lines safely."""
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if element in STRUCTURAL_METAL_CHARGES:
        return element
    if not element and res_name in STRUCTURAL_METAL_CHARGES:
        return res_name
    return None


def _parse_float_slice(line: str, start: int, end: int, default: float) -> float:
    raw = line[start:end].strip() if len(line) > start else ""
    return float(raw) if raw else default


def _mask_disulfides(candidates: list[_CandidateSite]) -> None:
    """Flag CYS pairs whose SG-SG distance is below the disulfide threshold."""
    cys_indices = [
        idx for idx, site in enumerate(candidates) if site.res_name == "CYS"
    ]
    if len(cys_indices) < 2:
        return

    sg_coords = np.array(
        [candidates[idx].centroid for idx in cys_indices], dtype=np.float64
    )
    diff = sg_coords[:, None, :] - sg_coords[None, :, :]
    distances = np.linalg.norm(diff, axis=-1)
    np.fill_diagonal(distances, np.inf)

    bonded = np.any(distances < DISULFIDE_CUTOFF_ANGSTROM, axis=1)
    for local_idx, is_bonded in enumerate(bonded):
        if is_bonded:
            candidates[cys_indices[local_idx]].mask_reason = MaskReason.DISULFIDE


def _mask_metal_coordinators(
    candidates: list[_CandidateSite],
    metals: list[MetalIon],
) -> None:
    """Flag titratable sites with any coordinating atom within cutoff of a metal ion."""
    if not metals:
        return

    metal_coords = np.array([m.coord for m in metals], dtype=np.float64)
    for site in candidates:
        if site.mask_reason is not MaskReason.NONE:
            continue
        atom_coords = np.array(site.atom_coords, dtype=np.float64)
        diff = atom_coords[:, None, :] - metal_coords[None, :, :]
        min_distance = float(np.min(np.linalg.norm(diff, axis=-1)))
        if min_distance < METAL_COORDINATION_CUTOFF_ANGSTROM:
            site.mask_reason = MaskReason.METAL_COORDINATED


def parse_pdb_text(
    pdb_content: str,
    *,
    include_termini: bool = True,
) -> ParsedStructure:
    """Parse wwPDB v3.30 text into a vectorized, biochemically masked structure."""
    chain_order: list[str] = []
    chains: dict[str, dict[tuple[int, str], _ResidueBuilder]] = {}
    metal_records: dict[tuple[str, int, str, str], tuple[str, _AtomRecord]] = {}
    warnings: list[str] = []

    seen_model = False
    in_first_model = True
    has_extra_models = False
    atom_count = 0

    for line in pdb_content.splitlines():
        record = line[0:6].strip()
        if record == "MODEL":
            if not seen_model:
                seen_model = True
                in_first_model = True
            else:
                has_extra_models = True
                in_first_model = False
            continue
        if record == "ENDMDL":
            if seen_model:
                in_first_model = False
            continue
        if not in_first_model or record not in ("ATOM", "HETATM"):
            continue
        if len(line) < 54:
            continue

        atom_name = line[12:16].strip()
        alt_loc = line[16].strip()
        res_name = line[17:20].strip().upper()
        chain_id = line[21].strip()
        res_seq = int(line[22:26].strip())
        i_code = line[26].strip()
        coord = (
            float(line[30:38]),
            float(line[38:46]),
            float(line[46:54]),
        )
        occupancy = _parse_float_slice(line, 54, 60, default=1.0)
        bfactor = _parse_float_slice(line, 60, 66, default=0.0)
        atom_rec = _AtomRecord(
            coord=coord,
            occupancy=occupancy,
            bfactor=bfactor,
            alt_loc=alt_loc,
        )

        if record == "ATOM":
            atom_count += 1
            if chain_id not in chains:
                chain_order.append(chain_id)
                chains[chain_id] = {}
            res_key = (res_seq, i_code)
            builder = chains[chain_id].get(res_key)
            if builder is None:
                builder = _ResidueBuilder(res_name=res_name)
                chains[chain_id][res_key] = builder

            existing = builder.atoms.get(atom_name)
            if existing is None or _should_replace_atom(existing, atom_rec):
                builder.atoms[atom_name] = atom_rec
        else:
            metal_elem = _resolve_metal_element(line, res_name)
            if metal_elem is not None:
                metal_key = (chain_id, res_seq, i_code, atom_name)
                existing_metal = metal_records.get(metal_key)
                if existing_metal is None or _should_replace_atom(
                    existing_metal[1], atom_rec
                ):
                    metal_records[metal_key] = (metal_elem, atom_rec)

    if atom_count == 0:
        raise ValueError("No valid ATOM records found in PDB input.")

    if has_extra_models:
        warnings.append("Multi-model PDB detected; parsed Model 1 only.")

    metals = [
        MetalIon(
            element=elem,
            charge=STRUCTURAL_METAL_CHARGES[elem],
            chain_id=chain_id,
            res_seq=res_seq,
            coord=rec.coord,
        )
        for (chain_id, res_seq, _i_code, _atom_name), (elem, rec) in (
            metal_records.items()
        )
    ]

    candidates: list[_CandidateSite] = []
    for chain_id in chain_order:
        res_items = list(chains[chain_id].items())
        if not res_items:
            continue

        if include_termini:
            (first_seq, first_icode), first_builder = res_items[0]
            n_atom = first_builder.atoms.get("N")
            if n_atom is not None:
                candidates.append(
                    _CandidateSite(
                        chain_id=chain_id,
                        res_seq=first_seq,
                        insertion_code=first_icode,
                        res_name="NTER",
                        group=TITRATABLE_GROUPS["NTER"],
                        centroid=n_atom.coord,
                        atom_coords=(n_atom.coord,),
                        plddt=n_atom.bfactor,
                    )
                )
            else:
                warnings.append(
                    f"Chain {chain_id or '?'} N-terminal residue "
                    f"{first_seq}{first_icode} lacks N atom; skipping NTER."
                )

        for (res_seq, i_code), builder in res_items:
            group = TITRATABLE_GROUPS.get(builder.res_name)
            if group is None:
                continue

            present = [
                builder.atoms[name]
                for name in group.centroid_atoms
                if name in builder.atoms
            ]
            label = f"{chain_id}:{res_seq}{i_code}:{builder.res_name}"
            if not present:
                warnings.append(
                    f"Residue {label} missing all centroid atoms "
                    f"{group.centroid_atoms}; skipped."
                )
                continue
            if len(present) < len(group.centroid_atoms):
                missing = tuple(
                    n for n in group.centroid_atoms if n not in builder.atoms
                )
                warnings.append(
                    f"Residue {label} missing centroid atoms {missing}; "
                    "using available subset."
                )

            atom_coords = tuple(a.coord for a in present)
            mean_xyz = np.mean(np.array(atom_coords, dtype=np.float64), axis=0)
            mean_plddt = float(np.mean([a.bfactor for a in present]))
            candidates.append(
                _CandidateSite(
                    chain_id=chain_id,
                    res_seq=res_seq,
                    insertion_code=i_code,
                    res_name=builder.res_name,
                    group=group,
                    centroid=(
                        float(mean_xyz[0]),
                        float(mean_xyz[1]),
                        float(mean_xyz[2]),
                    ),
                    atom_coords=atom_coords,
                    plddt=mean_plddt,
                )
            )

        if include_termini:
            (last_seq, last_icode), last_builder = res_items[-1]
            o_atom = last_builder.atoms.get("O")
            oxt_atom = last_builder.atoms.get("OXT")
            if o_atom is not None and oxt_atom is not None:
                atom_coords = (o_atom.coord, oxt_atom.coord)
                mean_xyz = np.mean(
                    np.array(atom_coords, dtype=np.float64), axis=0
                )
                mean_plddt = 0.5 * (o_atom.bfactor + oxt_atom.bfactor)
                candidates.append(
                    _CandidateSite(
                        chain_id=chain_id,
                        res_seq=last_seq,
                        insertion_code=last_icode,
                        res_name="CTER",
                        group=TITRATABLE_GROUPS["CTER"],
                        centroid=(
                            float(mean_xyz[0]),
                            float(mean_xyz[1]),
                            float(mean_xyz[2]),
                        ),
                        atom_coords=atom_coords,
                        plddt=mean_plddt,
                    )
                )
            else:
                warnings.append(
                    f"Chain {chain_id or '?'} terminal residue "
                    f"{last_seq}{last_icode} lacks OXT/O atoms; skipping CTER "
                    "(possible truncation)."
                )

    _mask_disulfides(candidates)
    _mask_metal_coordinators(candidates, metals)

    residues = tuple(
        ParsedResidue(
            chain_id=site.chain_id,
            res_seq=site.res_seq,
            insertion_code=site.insertion_code,
            res_name=site.res_name,
            group=site.group,
            centroid=site.centroid,
            plddt=site.plddt,
            mask_reason=site.mask_reason,
        )
        for site in candidates
    )

    if residues:
        coords = np.array([r.centroid for r in residues], dtype=np.float64)
        model_pkas = np.array(
            [r.group.model_pka for r in residues], dtype=np.float64
        )
        is_acidic = np.array(
            [r.group.is_acidic for r in residues], dtype=np.bool_
        )
        plddt = np.array([r.plddt for r in residues], dtype=np.float64)
        is_titratable = np.array(
            [r.is_titratable for r in residues], dtype=np.bool_
        )
    else:
        coords = np.empty((0, 3), dtype=np.float64)
        model_pkas = np.empty((0,), dtype=np.float64)
        is_acidic = np.empty((0,), dtype=np.bool_)
        plddt = np.empty((0,), dtype=np.float64)
        is_titratable = np.empty((0,), dtype=np.bool_)

    if metals:
        metal_coords = np.array([m.coord for m in metals], dtype=np.float64)
        metal_charges = np.array([m.charge for m in metals], dtype=np.float64)
    else:
        metal_coords = np.empty((0, 3), dtype=np.float64)
        metal_charges = np.empty((0,), dtype=np.float64)

    return ParsedStructure(
        residues=residues,
        metals=tuple(metals),
        coords=_freeze_float_array(coords),
        model_pkas=_freeze_float_array(model_pkas),
        is_acidic=_freeze_bool_array(is_acidic),
        plddt=_freeze_float_array(plddt),
        is_titratable=_freeze_bool_array(is_titratable),
        metal_coords=_freeze_float_array(metal_coords),
        metal_charges=_freeze_float_array(metal_charges),
        warnings=tuple(warnings),
    )


def parse_pdb_file(
    pdb_path: str | Path,
    *,
    include_termini: bool = True,
) -> ParsedStructure:
    """Read a PDB file from disk and parse it into a ParsedStructure."""
    path = Path(pdb_path)
    content = path.read_text(encoding="utf-8")
    return parse_pdb_text(content, include_termini=include_termini)
