# pHLUX ⚡🧬

A fast python engine for profiling how protein electrostatics hold up when a structure moves between cellular compartments with different pH and ionic strength.

![Status](https://img.shields.io/badge/status-pre--alpha-blue)
![Python](https://img.shields.io/badge/python-3.11%2B-3776AB)
![License](https://img.shields.io/badge/license-MIT-green)

<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://github.com/user-attachments/assets/a8469bb8-ef31-4b86-93f0-039cfc3ca57e">
    <source media="(prefers-color-scheme: light)" srcset="https://github.com/user-attachments/assets/a8469bb8-ef31-4b86-93f0-039cfc3ca57e">
    <img width="380" height="380" alt="pHLUX SEISMA Live pH Translocation" src="https://github.com/user-attachments/assets/a8469bb8-ef31-4b86-93f0-039cfc3ca57e">
  </picture>
</div>




## Why do we need it?

Most structural electrostatics tools evaluate a protein at a single static pH - Full constant-pH molecular dynamics can capture transitions, but it is far too slow for screening variants, and most ML stability predictors are trained almost exclusively around neutral pH (7.0–7.4).

**pHLUX** on the other hand, focuses specifically on the *transition* ($\Delta\text{State}$) — for example, blood plasma (pH 7.4) to lysosomal lumen (pH 4.7), or chloroplast stroma (pH 8.0) to plant vacuole (pH 5.2). Instead of treating the structure as static, it computes a signed, residue-level electrostatic shock metric (**SEISMA**, $\Delta E_{\text{electrostatic}}$) so you can tell which buried salt bridges destabilize ($\Delta E > 0$) and which actually stabilize ($\Delta E < 0$) in the target compartment.

I am super passionate about this project and cannot wait to see the value it may bring to researchers in any area involving proteins, bioinformaticians and the pharmaceutical industry (and ofc, any geek that likes seeing biology popping up on his screen like magic).

## Approach

- **Side-chain charge centroids** instead of $C_\alpha$ distances, keeping salt-bridge geometry accurate.
- **PROPKA 3 + FreeSASA** to estimate local residue $pK_a$ and continuous solvent-dependent dielectric screening ($\varepsilon_{\text{eff}}$).
- **Vectorized NumPy/SciPy** Debye-Hückel calculations rather than nested Python loops.
- **JSON environment presets** (`SOMA` for human/biologics compartments, `ROSA` for plant compartments) decoupled from the compute code.

## Current status & roadmap

This project is in active early development (pre-alpha).

- [x] Repository layout and dependency setup- [x] Built-in environment presets (`SOMA` for human biologics, `ROSA` for plant compartments and I am JUST getting started).
- [x] Immutable core data models (`CompartmentProfile`, `ResidueShock`, `TranslocationReport`)
- [x] Structure ingestion & cleanup (RCSB PDB, AlphaFold DB with pLDDT filtering, local mmCIF)
- [ ] Continuous $\varepsilon_{\text{eff}}$ coupling (PROPKA 3 + FreeSASA)
- [ ] Vectorized Debye-Hückel engine with side-chain charge centroids
- [ ] PyMOL `.pml` script generation for B-factor heatmap visualization
- [ ] Optional FastAPI wrapper for batch screening
- [ ] Way more to come.. 🍳 

## Repository layout as of now

```text
phlux/
├── backend/
│   ├── core/        # Pure-Python biophysical engine & data models
│   ├── api/         # FastAPI service layer (kept decoupled from core)
│   └── presets/     # Compartment thermodynamic profiles (JSON)
├── notebooks/       # ProThermDB validation & benchmarks
└── tests/           # pytest unit & regression tests
