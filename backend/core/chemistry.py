"""Thermodynamic constants and vectorized physical chemistry primitives."""

from collections.abc import Mapping
from dataclasses import dataclass
from enum import StrEnum
from types import MappingProxyType

import numpy as np
from numpy.typing import ArrayLike, NDArray

FloatArray = NDArray[np.float64]

# Physical constants (CODATA 2018 exact values)
R_KCAL_MOL_K: float = 1.98720425864083e-3
COULOMB_CONSTANT_KCAL_ANGSTROM: float = 332.063713

_AVOGADRO: float = 6.02214076e23
_ELEMENTARY_CHARGE: float = 1.602176634e-19
_VACUUM_PERMITTIVITY: float = 8.8541878128e-12
_BOLTZMANN: float = 1.380649e-23
_LN10: float = float(np.log(10.0))

# Prefactor for kappa^2 [Angstrom^-2] = prefactor * I [M] / (eps_r * T [K])
_DEBYE_HUCKEL_PREFACTOR: float = (
    2000.0 * _AVOGADRO * (_ELEMENTARY_CHARGE**2) * 1e-20
) / (_VACUUM_PERMITTIVITY * _BOLTZMANN)

# Empirical water dielectric model around 25 C (298.15 K)
_WATER_DIELECTRIC_REF: float = 78.36
_WATER_DIELECTRIC_TEMP_REF_K: float = 298.15
_WATER_DIELECTRIC_DECAY_PER_K: float = 0.00458


class IonizationType(StrEnum):
    """Protonation polarity of a titratable group."""

    ACIDIC = "acidic"
    BASIC = "basic"


@dataclass(frozen=True)
class TitratableGroup:
    """Canonical biophysical definition of an ionizable amino acid or terminus."""

    code: str
    kind: IonizationType
    model_pka: float
    centroid_atoms: tuple[str, ...]
    source: str

    @property
    def is_acidic(self) -> bool:
        """Return True if the group transitions from 0 to -1 as pH increases."""
        return self.kind is IonizationType.ACIDIC


TITRATABLE_GROUPS: Mapping[str, TitratableGroup] = MappingProxyType(
    {
        "ASP": TitratableGroup(
            code="ASP",
            kind=IonizationType.ACIDIC,
            model_pka=3.67,
            centroid_atoms=("OD1", "OD2"),
            source="Thurlkill et al., 2006",
        ),
        "GLU": TitratableGroup(
            code="GLU",
            kind=IonizationType.ACIDIC,
            model_pka=4.25,
            centroid_atoms=("OE1", "OE2"),
            source="Thurlkill et al., 2006",
        ),
        "HIS": TitratableGroup(
            code="HIS",
            kind=IonizationType.BASIC,
            model_pka=6.54,
            centroid_atoms=("ND1", "NE2"),
            source="Thurlkill et al., 2006",
        ),
        "CYS": TitratableGroup(
            code="CYS",
            kind=IonizationType.ACIDIC,
            model_pka=8.55,
            centroid_atoms=("SG",),
            source="Thurlkill et al., 2006",
        ),
        "TYR": TitratableGroup(
            code="TYR",
            kind=IonizationType.ACIDIC,
            model_pka=9.84,
            centroid_atoms=("OH",),
            source="Thurlkill et al., 2006",
        ),
        "LYS": TitratableGroup(
            code="LYS",
            kind=IonizationType.BASIC,
            model_pka=10.40,
            centroid_atoms=("NZ",),
            source="Thurlkill et al., 2006",
        ),
        "ARG": TitratableGroup(
            code="ARG",
            kind=IonizationType.BASIC,
            model_pka=13.80,
            centroid_atoms=("NH1", "NH2"),
            source="Fitch et al., 2015",
        ),
        "CTER": TitratableGroup(
            code="CTER",
            kind=IonizationType.ACIDIC,
            model_pka=3.67,
            centroid_atoms=("O", "OXT"),
            source="Thurlkill et al., 2006",
        ),
        "NTER": TitratableGroup(
            code="NTER",
            kind=IonizationType.BASIC,
            model_pka=8.00,
            centroid_atoms=("N",),
            source="Thurlkill et al., 2006",
        ),
    }
)


def get_titratable_group(code: str) -> TitratableGroup:
    """Retrieve a canonical TitratableGroup by PDB residue or terminus code."""
    normalized = code.strip().upper()
    if normalized not in TITRATABLE_GROUPS:
        valid_codes = ", ".join(sorted(TITRATABLE_GROUPS.keys()))
        raise ValueError(
            f"Unknown titratable group '{code}'. Valid codes: {valid_codes}"
        )
    return TITRATABLE_GROUPS[normalized]


def fractional_charge(
    ph: float | ArrayLike,
    pka: float | ArrayLike,
    is_acidic: bool | ArrayLike,
) -> FloatArray:
    """Compute vectorized Henderson-Hasselbalch fractional charges.

    Acidic groups transition 0 -> -1 with rising pH; basic groups transition +1 -> 0.
    """
    ph_arr = np.asarray(ph, dtype=np.float64)
    pka_arr = np.asarray(pka, dtype=np.float64)
    acidic_mask = np.asarray(is_acidic, dtype=np.bool_)

    exponent = np.where(acidic_mask, pka_arr - ph_arr, ph_arr - pka_arr)
    safe_exp = np.clip(exponent * _LN10, -500.0, 500.0)
    magnitude = 1.0 / (1.0 + np.exp(safe_exp))

    return np.where(acidic_mask, -magnitude, magnitude)


def wyman_linkage_ddg(
    pka_folded: float | ArrayLike,
    pka_unfolded: float | ArrayLike,
    ph_source: float | ArrayLike,
    ph_target: float | ArrayLike,
    temperature_k: float = 310.15,
) -> FloatArray:
    """Compute folding stability shift ddG (kcal/mol) via analytical Wyman linkage.

    Positive values indicate destabilization upon moving from ph_source to ph_target;
    negative values indicate stabilization.
    """
    if temperature_k <= 0.0:
        raise ValueError(f"temperature_k must be positive, got {temperature_k}")

    pka_f = np.asarray(pka_folded, dtype=np.float64)
    pka_u = np.asarray(pka_unfolded, dtype=np.float64)
    ph_1 = np.asarray(ph_source, dtype=np.float64)
    ph_2 = np.asarray(ph_target, dtype=np.float64)

    log_z_fold_target = np.logaddexp(0.0, (pka_f - ph_2) * _LN10)
    log_z_unfold_target = np.logaddexp(0.0, (pka_u - ph_2) * _LN10)
    log_z_fold_source = np.logaddexp(0.0, (pka_f - ph_1) * _LN10)
    log_z_unfold_source = np.logaddexp(0.0, (pka_u - ph_1) * _LN10)

    rt = R_KCAL_MOL_K * temperature_k
    return -rt * (
        (log_z_fold_target - log_z_unfold_target)
        - (log_z_fold_source - log_z_unfold_source)
    )


def water_dielectric(temperature_k: float = 298.15) -> float:
    """Estimate bulk water relative permittivity eps_r(T) around physiological range."""
    if temperature_k <= 0.0:
        raise ValueError(f"temperature_k must be positive, got {temperature_k}")

    exponent = -_WATER_DIELECTRIC_DECAY_PER_K * (
        temperature_k - _WATER_DIELECTRIC_TEMP_REF_K
    )
    return float(_WATER_DIELECTRIC_REF * np.exp(exponent))


def debye_huckel_kappa(
    ionic_strength_m: float,
    temperature_k: float = 310.15,
) -> float:
    """Compute inverse Debye screening length kappa (Angstrom^-1) for aqueous salt."""
    if ionic_strength_m < 0.0:
        raise ValueError(
            f"ionic_strength_m cannot be negative, got {ionic_strength_m}"
        )
    if temperature_k <= 0.0:
        raise ValueError(f"temperature_k must be positive, got {temperature_k}")
    if ionic_strength_m == 0.0:
        return 0.0

    eps_water = water_dielectric(temperature_k)
    return float(
        np.sqrt(
            _DEBYE_HUCKEL_PREFACTOR
            * ionic_strength_m
            / (eps_water * temperature_k)
        )
    )
