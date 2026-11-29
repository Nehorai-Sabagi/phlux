# 🧬 pHLUX: Protein Electrostatic Translocation Stability Engine

**High-throughput in silico biophysical platform for quantifying protein electrostatic stability across cellular compartments.**

![Status](https://img.shields.io/badge/status-pre--alpha-blue)
![Python](https://img.shields.io/badge/python-3.11%2B-3776AB)
![License](https://img.shields.io/badge/license-MIT-green)

## Overview

Proteins routinely translocate across cellular compartments with sharply contrasting pH and ionic strength (e.g., blood plasma pH 7.4 to lysosomal lumen pH 4.7, or chloroplast stroma pH 8.0 to plant vacuole pH 5.2). These shifts alter residue titration states, breaking buried salt bridges and driving denaturation or aggregation.

**pHLUX** computes signed, residue-level electrostatic stability shifts ($\Delta E_{\text{electrostatic}}$) using a vectorized Debye-Hückel framework coupled with empirical $pK_a$ prediction (**PROPKA 3**) and solvent accessibility (**FreeSASA**).

## Key Capabilities

- **Signed Differential Shock Mapping:** Distinguishes compartment-induced destabilization ($\Delta E > 0$) from acid/compartment-specific stabilization ($\Delta E < 0$).
- **Charge-Centroid Precision:** Computes electrostatic distances between ionizable side-chain centroids rather than $C_\alpha$ atoms.
- **Polymorphic Biological Presets:** Configuration-injected thermodynamic profiles for human/biologics (**SOMA**) and plant/agtech (**ROSA**) workflows.
- **Decoupled Architecture:** Pure-Python biophysical `core` separated from the asynchronous `FastAPI` service layer for seamless batch benchmarking.

## Repository Structure

```text
phlux/
├── backend/
│   ├── core/        # Pure biophysical compute engine & data contracts
│   ├── api/         # FastAPI async REST layer (decoupled from core)
│   └── presets/     # JSON thermodynamic compartment profiles (SOMA, ROSA)
├── notebooks/       # Validation benchmarks (ProThermDB / Colab Pro)
└── tests/           # Unit tests & biophysical regression suite