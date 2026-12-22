"""Unit tests for thermodynamic constants and vectorized physical chemistry."""

from dataclasses import FrozenInstanceError

import numpy as np
import pytest

from backend.core.chemistry import (
    TITRATABLE_GROUPS,
    IonizationType,
    debye_huckel_kappa,
    fractional_charge,
    get_titratable_group,
    water_dielectric,
    wyman_linkage_ddg,
)


def test_titratable_groups_registry_is_complete_and_immutable() -> None:
    """Verify all 9 documented groups exist with frozen tuples and read-only mapping."""
    assert len(TITRATABLE_GROUPS) == 9
    assert TITRATABLE_GROUPS["HIS"].centroid_atoms == ("ND1", "NE2")
    assert TITRATABLE_GROUPS["ARG"].model_pka == 13.80
    assert TITRATABLE_GROUPS["CYS"].centroid_atoms == ("SG",)
    assert isinstance(TITRATABLE_GROUPS["ASP"].centroid_atoms, tuple)
    assert TITRATABLE_GROUPS["ASP"].kind is IonizationType.ACIDIC
    assert TITRATABLE_GROUPS["LYS"].kind is IonizationType.BASIC

    with pytest.raises(TypeError):
        TITRATABLE_GROUPS["FAKE"] = TITRATABLE_GROUPS["ASP"]  # type: ignore[index]

    with pytest.raises(FrozenInstanceError):
        TITRATABLE_GROUPS["HIS"].model_pka = 7.0  # type: ignore[misc]


def test_get_titratable_group_normalizes_and_validates() -> None:
    """Ensure case/whitespace normalization works and unknown codes fail clearly."""
    his = get_titratable_group("  his ")
    assert his.code == "HIS"
    assert his.is_acidic is False

    with pytest.raises(ValueError, match="Valid codes"):
        get_titratable_group("ALA")


def test_henderson_hasselbalch_midpoint_oracles() -> None:
    """At pH == pKa, acids carry -0.5 charge and bases carry +0.5 charge."""
    acid_q = fractional_charge(ph=3.67, pka=3.67, is_acidic=True)
    base_q = fractional_charge(ph=6.54, pka=6.54, is_acidic=False)

    assert float(acid_q) == pytest.approx(-0.5, abs=1e-12)
    assert float(base_q) == pytest.approx(0.5, abs=1e-12)


def test_henderson_hasselbalch_vectorized_limits() -> None:
    """Verify vectorized charge arrays hit physical 0/-1/+1 limits without overflow."""
    codes = ("ASP", "GLU", "HIS", "LYS", "ARG")
    pkas = np.array([TITRATABLE_GROUPS[c].model_pka for c in codes])
    is_acidic = np.array([TITRATABLE_GROUPS[c].is_acidic for c in codes])

    low_ph = fractional_charge(ph=-50.0, pka=pkas, is_acidic=is_acidic)
    high_ph = fractional_charge(ph=60.0, pka=pkas, is_acidic=is_acidic)

    assert np.allclose(low_ph, np.array([0.0, 0.0, 1.0, 1.0, 1.0]))
    assert np.allclose(high_ph, np.array([-1.0, -1.0, 0.0, 0.0, 0.0]))


def test_wyman_linkage_zero_oracles() -> None:
    """ddG must be exactly zero when pH is unchanged or pKa is unperturbed."""
    same_ph = wyman_linkage_ddg(
        pka_folded=4.0,
        pka_unfolded=6.54,
        ph_source=7.4,
        ph_target=7.4,
    )
    unperturbed_pka = wyman_linkage_ddg(
        pka_folded=6.54,
        pka_unfolded=6.54,
        ph_source=7.4,
        ph_target=4.7,
    )

    assert float(same_ph) == pytest.approx(0.0, abs=1e-12)
    assert float(unperturbed_pka) == pytest.approx(0.0, abs=1e-12)


def test_wyman_linkage_antisymmetry_and_buried_residue_physics() -> None:
    """Verify reversibility and correct destabilization/stabilization signs."""
    his_forward = wyman_linkage_ddg(
        pka_folded=4.0,
        pka_unfolded=6.54,
        ph_source=7.4,
        ph_target=4.7,
        temperature_k=310.15,
    )
    his_reverse = wyman_linkage_ddg(
        pka_folded=4.0,
        pka_unfolded=6.54,
        ph_source=4.7,
        ph_target=7.4,
        temperature_k=310.15,
    )
    assert float(his_forward) > 2.0
    assert float(his_forward) == pytest.approx(-float(his_reverse), abs=1e-12)

    asp_forward = wyman_linkage_ddg(
        pka_folded=6.5,
        pka_unfolded=3.67,
        ph_source=7.4,
        ph_target=4.7,
        temperature_k=310.15,
    )
    assert float(asp_forward) < -2.0


def test_wyman_linkage_rejects_non_positive_temperature() -> None:
    """Temperature in Kelvin must be strictly positive."""
    with pytest.raises(ValueError, match="temperature_k"):
        wyman_linkage_ddg(4.0, 6.54, 7.4, 4.7, temperature_k=0.0)


def test_water_dielectric_temperature_coupling() -> None:
    """Verify exact 25C reference, 37C physiological drop, and input guardrails."""
    eps_25c = water_dielectric(298.15)
    eps_37c = water_dielectric(310.15)

    assert eps_25c == pytest.approx(78.36, abs=1e-12)
    assert eps_37c == pytest.approx(74.17, abs=0.05)
    assert eps_37c < eps_25c

    with pytest.raises(ValueError, match="temperature_k"):
        water_dielectric(-10.0)


def test_debye_huckel_kappa_oracles_and_guardrails() -> None:
    """Verify zero salt oracle, textbook Debye lengths, and negative-salt rejection."""
    assert debye_huckel_kappa(0.0, temperature_k=310.15) == 0.0

    kappa_1m = debye_huckel_kappa(1.0, temperature_k=298.15)
    assert (1.0 / kappa_1m) == pytest.approx(3.04, abs=0.01)

    kappa_phys = debye_huckel_kappa(0.15, temperature_k=298.15)
    assert (1.0 / kappa_phys) == pytest.approx(7.85, abs=0.02)

    with pytest.raises(ValueError, match="ionic_strength_m"):
        debye_huckel_kappa(-0.1)
