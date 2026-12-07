"""Unit tests for the compartment presets loader."""

import pytest

from backend.core.models import CompartmentProfile
from backend.core.presets import (
    _load_all_presets,
    get_compartment,
    list_compartments,
)


def test_list_compartments_returns_expected_counts() -> None:
    """Verify SOMA and ROSA contain the expected preset counts and keys."""
    soma = list_compartments("SOMA")
    rosa = list_compartments("ROSA")

    assert len(soma) == 11
    assert len(rosa) == 7
    assert "lysosome" in soma
    assert "chloroplast_stroma" in rosa


def test_get_compartment_valid_soma() -> None:
    """Verify SOMA preset loads accurately into a CompartmentProfile."""
    lysosome = get_compartment("SOMA", "lysosome")

    assert isinstance(lysosome, CompartmentProfile)
    assert lysosome.name == "lysosome"
    assert lysosome.ph == 4.7
    assert lysosome.ionic_strength_m == 0.15
    assert lysosome.temperature_k == 310.15


def test_get_compartment_valid_rosa() -> None:
    """Verify ROSA preset preserves 25C (298.15K) physiological temperature."""
    stroma = get_compartment("ROSA", "chloroplast_stroma")

    assert stroma.ph == 8.0
    assert stroma.ionic_strength_m == 0.12
    assert stroma.temperature_k == 298.15


def test_invalid_domain_raises_value_error() -> None:
    """Ensure invalid biological domains fail with available options."""
    with pytest.raises(ValueError, match="Valid domains"):
        get_compartment("FUNGI", "lysosome")

    with pytest.raises(ValueError, match="Valid domains"):
        list_compartments("FUNGI")


def test_invalid_compartment_typo_suggests_close_match() -> None:
    """Ensure close typos trigger a difflib suggestion in the error message."""
    with pytest.raises(ValueError, match=r"Did you mean 'lysosome'\?"):
        get_compartment("SOMA", "lysosom")


def test_invalid_compartment_without_close_match() -> None:
    """Ensure unrelated names fail cleanly without suggesting a match."""
    with pytest.raises(ValueError, match="Available:") as exc_info:
        get_compartment("SOMA", "zzzzz_nonexistent")

    assert "Did you mean" not in str(exc_info.value)


def test_presets_loading_is_cached() -> None:
    """Verify repeated lookups hit the in-memory cache instead of disk I/O."""
    _load_all_presets.cache_clear()

    get_compartment("SOMA", "lysosome")
    get_compartment("ROSA", "apoplast")

    info = _load_all_presets.cache_info()
    assert info.misses == 1
    assert info.hits == 1
