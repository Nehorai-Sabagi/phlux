"""Loader and accessor for thermodynamic compartment presets."""

from difflib import get_close_matches
from functools import cache
import json
from pathlib import Path

from backend.core.models import CompartmentProfile

PRESETS_PATH = Path(__file__).resolve().parent.parent / "presets" / "compartments.json"


@cache
def _load_all_presets() -> dict[str, dict[str, CompartmentProfile]]:
    """Load and parse compartments.json into domain-grouped profiles."""
    raw_data = json.loads(PRESETS_PATH.read_text(encoding="utf-8"))
    presets: dict[str, dict[str, CompartmentProfile]] = {}

    for domain, compartments in raw_data.items():
        presets[domain] = {
            key: CompartmentProfile(
                name=key,
                ph=entry["ph"],
                ionic_strength_m=entry["ionic_strength_m"],
                temperature_k=entry.get("temperature_k", 310.15),
                reference=entry.get("reference", ""),
            )
            for key, entry in compartments.items()
        }

    return presets


def list_compartments(domain: str) -> list[str]:
    """Return sorted compartment keys available for a biological domain."""
    presets = _load_all_presets()
    if domain not in presets:
        valid_domains = ", ".join(sorted(presets.keys()))
        raise ValueError(
            f"Unknown domain '{domain}'. Valid domains: {valid_domains}"
        )
    return sorted(presets[domain].keys())


def get_compartment(domain: str, name: str) -> CompartmentProfile:
    """Retrieve an immutable CompartmentProfile by domain and compartment key."""
    presets = _load_all_presets()
    if domain not in presets:
        valid_domains = ", ".join(sorted(presets.keys()))
        raise ValueError(
            f"Unknown domain '{domain}'. Valid domains: {valid_domains}"
        )

    domain_compartments = presets[domain]
    if name not in domain_compartments:
        suggestion = get_close_matches(name, domain_compartments.keys(), n=1)
        hint = f" Did you mean '{suggestion[0]}'?" if suggestion else ""
        valid_names = ", ".join(sorted(domain_compartments.keys()))
        raise ValueError(
            f"Unknown compartment '{name}' in domain '{domain}'.{hint} "
            f"Available: {valid_names}"
        )

    return domain_compartments[name]
