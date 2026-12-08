"""Loader and accessor for thermodynamic compartment presets."""

import json
from collections.abc import Mapping
from difflib import get_close_matches
from functools import cache
from pathlib import Path
from types import MappingProxyType

from backend.core.models import CompartmentProfile

PRESETS_PATH = Path(__file__).resolve().parent.parent / "presets" / "compartments.json"


@cache
def _load_all_presets(
    presets_path: Path = PRESETS_PATH,
) -> Mapping[str, Mapping[str, CompartmentProfile]]:
    """Load and parse a presets JSON file into immutable domain mappings."""
    raw_data = json.loads(presets_path.read_text(encoding="utf-8"))
    presets: dict[str, Mapping[str, CompartmentProfile]] = {}

    for domain, compartments in raw_data.items():
        normalized_domain = domain.strip().upper()
        presets[normalized_domain] = MappingProxyType(
            {
                key.strip().lower(): CompartmentProfile(
                    name=key.strip().lower(),
                    ph=entry["ph"],
                    ionic_strength_m=entry["ionic_strength_m"],
                    temperature_k=entry.get("temperature_k", 310.15),
                    reference=entry.get("reference", ""),
                    label=entry.get("label", ""),
                )
                for key, entry in compartments.items()
            }
        )

    return MappingProxyType(presets)


def _get_domain_compartments(
    domain: str,
    presets_path: Path | None = None,
) -> Mapping[str, CompartmentProfile]:
    """Resolve the presets path, normalize the domain, and return its mapping."""
    resolved_path = (presets_path or PRESETS_PATH).resolve()
    presets = _load_all_presets(resolved_path)
    normalized_domain = domain.strip().upper()

    if normalized_domain not in presets:
        valid_domains = ", ".join(sorted(presets.keys()))
        raise ValueError(
            f"Unknown domain '{domain}'. Valid domains: {valid_domains}"
        )

    return presets[normalized_domain]


def list_compartments(
    domain: str,
    presets_path: Path | None = None,
) -> list[str]:
    """Return sorted compartment keys available for a biological domain."""
    domain_compartments = _get_domain_compartments(domain, presets_path)
    return sorted(domain_compartments.keys())


def get_compartment(
    domain: str,
    name: str,
    presets_path: Path | None = None,
) -> CompartmentProfile:
    """Retrieve an immutable CompartmentProfile by domain and compartment key."""
    domain_compartments = _get_domain_compartments(domain, presets_path)
    normalized_name = name.strip().lower()

    if normalized_name not in domain_compartments:
        suggestion = get_close_matches(
            normalized_name, domain_compartments.keys(), n=1
        )
        hint = f" Did you mean '{suggestion[0]}'?" if suggestion else ""
        valid_names = ", ".join(sorted(domain_compartments.keys()))
        raise ValueError(
            f"Unknown compartment '{name}' in domain '{domain}'.{hint} "
            f"Available: {valid_names}"
        )

    return domain_compartments[normalized_name]
