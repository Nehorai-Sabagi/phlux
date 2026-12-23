# 🧬 pHLUX

<div align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://github.com/user-attachments/assets/a8469bb8-ef31-4b86-93f0-039cfc3ca57e">
    <source media="(prefers-color-scheme: light)" srcset="https://github.com/user-attachments/assets/a8469bb8-ef31-4b86-93f0-039cfc3ca57e">
    <img width="380" height="380" alt="pHLUX SEISMA Live pH Translocation" src="https://github.com/user-attachments/assets/a8469bb8-ef31-4b86-93f0-039cfc3ca57e">
  </picture>
</div>

**High-Throughput Biophysical Intelligence Platform for Protein Electrostatic Translocation Analysis**

[![CI](https://github.com/Nehorai-Sabagi/phlux/actions/workflows/ci.yml/badge.svg)](https://github.com/Nehorai-Sabagi/phlux/actions/workflows/ci.yml)
[![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

`pHLUX` models how protein electrostatic stability and colloidal developability shift when a macromolecule translocates between distinct biological compartments (e.g., bloodstream plasma $`\to`$ lysosome, or plant apoplast $`\to`$ vacuole). It replaces slow desktop-only workflows with a vectorized, sub-second Python compute engine designed for cloud-native deployment and high-throughput variant screening.

---

## Core Biophysical Model

Rather than relying on static neutral-pH snapshots or naive pairwise Coulomb sums, `pHLUX` uses a **two-legged vectorized physics engine** (`NumPy` + `scipy.spatial.cKDTree`) that separates total thermodynamic stability from mechanistic salt-bridge breakdown:

### 1. Thermodynamic Stability — Analytical Wyman Linkage
Pairwise Coulomb terms alone have a classic biophysical blind spot: a buried, isolated ionizable residue (e.g., an internal Histidine with no nearby salt-bridge partner) incurs a severe desolvation (Born) penalty upon protonation, yet produces $`\Delta E_{\text{Coulomb}} \approx 0`$.

Using folded $`pK_{a,i}^{\text{fold}}`$ (via **PROPKA 3.0**) alongside canonical unfolded reference values $`pK_{a,i}^{\text{unfold}}`$, `pHLUX` computes the closed-form stability shift across a pH transition ($`\text{pH}_1 \to \text{pH}_2`$) in a single numerically stable vectorized pass (`np.logaddexp`):

$$
\Delta\Delta G_i^{\text{Wyman}}(\text{pH}_1 \to \text{pH}_2) = -RT \left[ \ln\!\left(\frac{1 + 10^{pK_{a,i}^{\text{fold}} - \text{pH}_2}}{1 + 10^{pK_{a,i}^{\text{unfold}} - \text{pH}_2}}\right) - \ln\!\left(\frac{1 + 10^{pK_{a,i}^{\text{fold}} - \text{pH}_1}}{1 + 10^{pK_{a,i}^{\text{unfold}} - \text{pH}_1}}\right) \right]
$$

*Sign convention:* $`\Delta\Delta G > 0`$ indicates destabilization of the folded state; $`\Delta\Delta G < 0`$ indicates stabilization.

### 2. Mechanistic Electrostatics — Henderson–Hasselbalch & Screened Coulomb (Debye–Hückel)
To pinpoint **which specific salt bridges break or form** and capture **ionic-strength ($I$) effects** omitted by PROPKA, `pHLUX` computes vectorized fractional charges and distance-indexed pairwise energies:

$$
q_{\text{acid}}(\text{pH}) = \frac{-1}{1 + 10^{pK_a - \text{pH}}}, \qquad q_{\text{base}}(\text{pH}) = \frac{+1}{1 + 10^{\text{pH} - pK_a}}
$$

$$
E_{ij}(\text{pH}, I, T) = \frac{332.0637 \cdot q_i(\text{pH})\, q_j(\text{pH})}{\varepsilon_{ij} \cdot r_{ij}} \cdot e^{-\kappa_{ij} r_{ij}} \quad [\text{kcal/mol}]
$$

* **Geometric Dielectric Averaging (Mehler–Solmajer):** $`\varepsilon_{ij} = \sqrt{\varepsilon_i \varepsilon_j}`$ prevents the severe underestimation introduced by arithmetic averaging across buried–exposed residue pairs.
* **Ionic Screening Core-Exclusion:** Mobile salt ions ($`\text{Na}^+/\text{Cl}^-`$) do not penetrate the hydrophobic core. Effective screening is modulated by mutual relative solvent accessibility (**FreeSASA**): $`\kappa_{ij} = \kappa(I, T) \cdot \sqrt{\text{rSASA}_i \cdot \text{rSASA}_j}`$, yielding full Debye–Hückel screening on the surface and $`\kappa_{ij} \to 0`$ deep inside the core.
* **Signed Energy Shifts:** $`\Delta E_{ij} = E_{ij}(\text{target}) - E_{ij}(\text{source})`$ preserves destabilizing vs. stabilizing directionality.

### 3. Temperature Coupling, Structural Masking & Colloidal Developability
* **Canonical Constants & Charge Centroids:** Model $`pK_a`$ values from **Thurlkill et al. (2006)** and **Fitch et al. (2015)** ($`\text{Arg } pK_a = 13.80`$), mapped onto geometric resonance charge centroids (`OD1/OD2`, `OE1/OE2`, `ND1/NE2`, `NH1/NH2`, `O/OXT`).
* **Full Temperature Coupling (`temperature_k`):** Domain temperature ($`310.15\text{ K}`$ for mammalian **SOMA** vs. $`298.15\text{ K}`$ for plant **ROSA**) directly drives bulk water permittivity $`\varepsilon_{\text{water}}(T) = 78.36\, e^{-0.00458(T - 298.15)}`$, the inverse Debye length $`\kappa(I, T)`$, and the thermal factor $RT$.
* **Colloidal Instability Screening:** Computes structural isoelectric point ($pI$), flags **$pI$-crossing transitions** ($`Q_{\text{net}} \approx 0`$ — a primary driver of aggregation in antibodies, ADCs, and food-tech proteins), and tracks **surface charge patch** shifts.
* **Smart Structural Masking:** Automatically detects disulfide-bonded cysteines ($`\text{SG–SG} < 2.2\text{ \AA}`$) and metal-coordinating residues ($`< 2.8\text{ \AA}`$ from $`\text{Zn}^{2+}, \text{Ca}^{2+}, \text{Mg}^{2+}`$) instead of blindly stripping `HETATM` records, preventing false-positive stability alerts in metalloproteins and zinc fingers.
* **Hybrid Structural Ingestion:** Fetches experimental structures from **RCSB PDB** with automatic fallback to **AlphaFold DB**, retaining per-residue **pLDDT** scores to flag low-confidence disordered regions.

---

## System Architecture

`pHLUX` follows a **Decoupled Modular Monolith** architecture: the scientific core (`backend/core`) has zero web or I/O framework dependencies, enabling clean unit verification and seamless horizontal worker scaling as load grows.

```text
  [React / Vite + 3Dmol.js / Mol* (Client-Side WebGL)]   ◄── JSON Report + PyMOL (.pml) Export
                         │ REST / OpenAPI
                         ▼
         [FastAPI + Uvicorn (Pydantic Validation)]
                │                         │
                ▼                         ▼
   [Redis Parameter-Aware Cache]   [backend/core (Pure Scientific Engine)]
    (PDB + Domain + Route + Ver)     ├── presets.py   (SOMA & ROSA JSON loader + MappingProxyType)
                                     ├── chemistry.py (Constants, HH, Wyman, Debye-Huckel)
                                     ├── parser.py    (PDB/AFDB, Centroids, SS/Metal Masking)
                                     └── electrostatics.py (cKDTree, PROPKA 3, FreeSASA, pI)
```

### Engineering & DevOps Standards
* **Policy-as-Code Presets:** Compartments (**SOMA** and **ROSA**) are loaded from versioned JSON profiles via dependency injection (`presets_path`), protected against cache poisoning by deep `MappingProxyType` immutability and frozen dataclasses (`@dataclass(frozen=True)`).
* **Multi-Tier Caching:** In-process `@functools.cache` for compartment presets paired with parameter-aware **Redis** caching at the API boundary for hot structures.
* **Stateless Visualization & Interoperability:** Heavy 3D rendering is offloaded to the client GPU (`3Dmol.js` / `Mol*`), while automated **PyMOL (`.pml`)** script generation bridges rapid web screening with desktop structural analysis.
* **Containerization & CI/CD:** Managed via a single source of truth (`pyproject.toml`). Automated **GitHub Actions** CI runs `pytest` across **Python 3.12, 3.13, and 3.14** under least-privilege permissions (`contents: read`), alongside **Ruff** linting and **Multi-Stage Docker** builds targeting `python:3.12-slim` with a non-root runtime user.

---

## Intentional Non-Goals (Out of Scope)

To preserve sub-second latency and high-throughput screening scalability, the following are deliberately excluded from the core engine:

* **Full Poisson–Boltzmann Solvers (APBS / DelPhi) & MCCE:** Break sub-second screening latency and duplicate existing desktop academic tools.
* **Constant-pH Molecular Dynamics (CpHMD):** Computationally prohibitive for interactive web screening and variant libraries.
* **Premature Microservices / Rigid Distroless Images:** Avoids unnecessary distributed-systems overhead and `glibc` incompatibilities with compiled scientific C/C++ extensions (`FreeSASA`, `SciPy`).

---

## Project Status & Roadmap

### Phase 1 — Core Engine & Foundation
- [x] Immutable domain models (`CompartmentProfile`, `TranslocationRoute`, `TitratableGroup`)
- [x] Policy-as-Code **SOMA** & **ROSA** compartment presets with read-only cache hardening & DI
- [x] Scientific specification of canonical $`pK_a`$ tables and PDB charge centroids (`docs/titratable_residues.md`)
- [x] Packaging (`pyproject.toml`) & GitHub Actions CI matrix (Python 3.12–3.14)
- [x] Vectorized physical chemistry engine (`backend/core/chemistry.py`: Henderson–Hasselbalch, Wyman Linkage, $`\varepsilon_{\text{water}}(T)`$, Debye–Hückel $`\kappa`$)
- [ ] Structural parser (`backend/core/parser.py`: PDB/AlphaFold ingestion, centroid mapping, disulfide & metal-coordination masking, `OXT` fallback)
- [ ] Vectorized electrostatic & colloidal engine (`backend/core/electrostatics.py`: `cKDTree`, PROPKA 3.0, FreeSASA, $pI$ crossing, surface charge patches)

### Phase 2 — Cloud Platform & Interoperability
- [ ] Async **FastAPI** service with Pydantic validation & parameter-aware **Redis** caching
- [ ] **PyMOL (`.pml`)** script exporter & **React / Vite** client with **3Dmol.js / Mol\*** WebGL viewer
- [ ] Multi-stage `python:3.12-slim` (Non-Root) Docker build & container registry pipeline
- [ ] Empirical weight calibration against **ProThermDB** and local rotamer repacking for rescue-mutation screening

---

## Repository Structure

```text
phlux/
├── .github/workflows/ci.yml        # Automated pytest CI matrix (Python 3.12–3.14)
├── backend/
│   ├── api/                        # FastAPI service layer (Phase 2)
│   ├── core/
│   │   ├── chemistry.py            # Thermodynamic constants, HH, Wyman, Debye-Huckel
│   │   ├── models.py               # Frozen domain dataclasses
│   │   └── presets.py              # SOMA / ROSA JSON loader with MappingProxyType
│   └── presets/
│       └── compartments.json       # Versioned SOMA & ROSA compartment profiles
├── docs/
│   └── titratable_residues.md      # Cited pKa tables and charge centroid specifications
├── tests/                          # Unit tests and physical oracle benchmarks
└── pyproject.toml                  # Package metadata, runtime & dev dependencies
```

---

## Quick Start

Requires **Python 3.12+**.

```bash
git clone [https://github.com/Nehorai-Sabagi/phlux.git](https://github.com/Nehorai-Sabagi/phlux.git)
cd phlux

python3 -m venv .venv
source .venv/bin/activate

pip install -e ".[dev]"
pytest -v
```

---

## Scientific References

1. Thurlkill, R. L., Grimsley, G. R., Scholtz, J. M., & Pace, C. N. (2006). *pK values of the ionizable groups of proteins.* Protein Science, 15(5), 1214–1218.
2. Fitch, C. A., Platzer, G., Okon, M., Garcia-Moreno, B. E., & McIntosh, L. P. (2015). *Arginine: Its pKa value revisited.* Protein Science, 24(5), 752–761.

---

## License

Released under the [MIT License](LICENSE).
