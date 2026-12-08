"""Unit tests for core biophysical data models."""

from dataclasses import FrozenInstanceError

import pytest

from backend.core.models import (
    CompartmentProfile,
    ResidueShock,
    TranslocationReport,
)


def test_compartment_profile_defaults() -> None:
    """Verify default temperature, empty reference, and label fallback to name."""
    profile = CompartmentProfile(
        name="blood_plasma",
        ph=7.4,
        ionic_strength_m=0.15,
    )
    assert profile.temperature_k == 310.15
    assert profile.reference == ""
    assert profile.label == "blood_plasma"


def test_compartment_profile_custom_label() -> None:
    """Verify explicit display labels are preserved."""
    profile = CompartmentProfile(
        name="acidic_tme",
        ph=6.5,
        ionic_strength_m=0.15,
        label="Acidic Tumor Microenvironment",
    )
    assert profile.label == "Acidic Tumor Microenvironment"


def test_compartment_profile_is_frozen() -> None:
    """Ensure thermodynamic parameters cannot be mutated after creation."""
    profile = CompartmentProfile(name="lysosome", ph=4.7, ionic_strength_m=0.15)
    with pytest.raises(FrozenInstanceError):
        profile.ph = 7.4  # type: ignore[misc]


def test_residue_shock_magnitude_and_defaults() -> None:
    """Verify shock_magnitude returns absolute value and plddt defaults to None."""
    shock = ResidueShock(
        chain_id="A",
        residue_number=42,
        residue_name="HIS",
        charge_source=0.1,
        charge_target=0.98,
        delta_e_kcal=-2.4,
        relative_sasa=0.12,
    )
    assert shock.shock_magnitude == 2.4
    assert shock.plddt is None


def test_residue_shock_is_frozen() -> None:
    """Ensure computed residue shock records are immutable."""
    shock = ResidueShock(
        chain_id="A",
        residue_number=42,
        residue_name="HIS",
        charge_source=0.1,
        charge_target=0.98,
        delta_e_kcal=1.5,
        relative_sasa=0.12,
        plddt=91.2,
    )
    with pytest.raises(FrozenInstanceError):
        shock.delta_e_kcal = 0.0  # type: ignore[misc]


def test_translocation_report_isolated_residue_lists() -> None:
    """Ensure default_factory creates independent lists for each report instance."""
    source = CompartmentProfile(name="blood_plasma", ph=7.4, ionic_strength_m=0.15)
    target = CompartmentProfile(name="lysosome", ph=4.7, ionic_strength_m=0.15)

    report_a = TranslocationReport("1AKI", source, target, -1.8)
    report_b = TranslocationReport("2LYZ", source, target, 0.5)

    shock = ResidueShock("A", 15, "HIS", 0.1, 0.95, -1.8, 0.25)
    report_a.residues.append(shock)

    assert len(report_a.residues) == 1
    assert len(report_b.residues) == 0
