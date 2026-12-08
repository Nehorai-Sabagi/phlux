"""Core biophysical data structures for the pHLUX translocation engine."""

from dataclasses import dataclass, field


@dataclass(frozen=True)
class CompartmentProfile:
    """Thermodynamic parameters defining a cellular compartment."""

    name: str
    ph: float
    ionic_strength_m: float
    temperature_k: float = 310.15
    reference: str = ""
    label: str = ""

    def __post_init__(self) -> None:
        if not self.label:
            object.__setattr__(self, "label", self.name)


@dataclass(frozen=True)
class ResidueShock:
    """Electrostatic stability shift for a single titratable residue."""

    chain_id: str
    residue_number: int
    residue_name: str
    charge_source: float
    charge_target: float
    delta_e_kcal: float
    relative_sasa: float
    plddt: float | None = None

    @property
    def shock_magnitude(self) -> float:
        """Absolute magnitude of the electrostatic shock (kcal/mol)."""
        return abs(self.delta_e_kcal)


@dataclass
class TranslocationReport:
    """Aggregated stability report for a protein moving between compartments."""

    pdb_id: str
    source: CompartmentProfile
    target: CompartmentProfile
    total_delta_e_kcal: float
    residues: list[ResidueShock] = field(default_factory=list)
