"""Unit tests for the compartment presets loader."""

import json
from pathlib import Path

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
    assert lysosome.label != ""


def test_get_compartment_valid_rosa() -> None:
    """Verify ROSA preset preserves 25C (298.15K) physiological temperature."""
    stroma = get_compartment("ROSA", "chloroplast_stroma")

    assert stroma.ph == 8.0
    assert stroma.ionic_strength_m == 0.12
    assert stroma.temperature_k == 298.15


def test_input_normalization_ignores_case_and_padding() -> None:
    """Verify leading/trailing whitespace and casing are normalized safely."""
    profile = get_compartment("  soma ", "  LYSOSOME\t")

    assert profile.name == "lysosome"
    assert list_compartments(" rosa ") == list_compartments("ROSA")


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


def test_presets_cache_is_read_only() -> None:
    """Ensure cached domain and compartment mappings block external mutation."""
    presets = _load_all_presets()

    with pytest.raises(TypeError):
        presets["NEW_DOMAIN"] = {}  # type: ignore[index]

    with pytest.raises(TypeError):
        presets["SOMA"]["lysosome"] = presets["ROSA"]["apoplast"]  # type: ignore[index]


def test_custom_presets_path_injection(tmp_path: Path) -> None:
    """Verify custom JSON files can be injected without touching default presets."""
    custom_data = {
        "ROSA": {
            "xylem_sap": {
                "label": "Xylem Sap (Tomato)",
                "ph": 5.8,
                "ionic_strength_m": 0.05,
                "temperature_k": 298.15,
            },
            "minimal_entry": {
                "ph": 6.2,
                "ionic_strength_m": 0.10,
            },
        }
    }
    custom_file = tmp_path / "custom_rosa.json"
    custom_file.write_text(json.dumps(custom_data), encoding="utf-8")

    xylem = get_compartment("rosa", "XYLEM_SAP", presets_path=custom_file)
    minimal = get_compartment("ROSA", "minimal_entry", presets_path=custom_file)

    assert xylem.label == "Xylem Sap (Tomato)"
    assert xylem.ph == 5.8
    assert minimal.label == "minimal_entry"
    assert list_compartments("ROSA", presets_path=custom_file) == [
        "minimal_entry",
        "xylem_sap",
    ]
