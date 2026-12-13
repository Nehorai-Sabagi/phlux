# Titratable Residue Definitions & Intrinsic $pK_a$ Specification

This document defines the canonical biophysical constants, PDB charge-centroid atom mappings, and chain-termini policies used by the `pHLUX` electrostatic engine (`v0.1`).

---

## 1. Ionizable Side Chains & Termini

Intrinsic model $pK_a$ values follow **Thurlkill et al. (2006)** (measured in blocked alanine pentapeptides in 0.1 M KCl at 25 °C), supplemented by **Fitch et al. (2015)** for the arginine guanidinium group.

| Group | PDB Code | Type | Charge Transition (Low $\to$ High pH) | Model $pK_a$ | Charge Centroid Atom(s) | Source |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| Aspartate | `ASP` | Acidic | $0 \to -1$ | $3.67 \pm 0.04$ | Midpoint(`OD1`, `OD2`) | Thurlkill et al., 2006 |
| Glutamate | `GLU` | Acidic | $0 \to -1$ | $4.25 \pm 0.05$ | Midpoint(`OE1`, `OE2`) | Thurlkill et al., 2006 |
| Histidine | `HIS` | Basic | $+1 \to 0$ | $6.54 \pm 0.04$ | Midpoint(`ND1`, `NE2`) | Thurlkill et al., 2006 |
| Cysteine | `CYS` | Acidic | $0 \to -1$ | $8.55 \pm 0.03$ | `SG` | Thurlkill et al., 2006 |
| Tyrosine | `TYR` | Acidic | $0 \to -1$ | $9.84 \pm 0.11$ | `OH` | Thurlkill et al., 2006 |
| Lysine | `LYS` | Basic | $+1 \to 0$ | $10.40 \pm 0.08$ | `NZ` | Thurlkill et al., 2006 |
| Arginine | `ARG` | Basic | $+1 \to 0$ | $13.80 \pm 0.10$ | Midpoint(`NH1`, `NH2`) | Fitch et al., 2015 |
| C-terminus | `CTER` | Acidic | $0 \to -1$ | $3.67 \pm 0.03$ | Midpoint(`O`, `OXT`) | Thurlkill et al., 2006 |
| N-terminus | `NTER` | Basic | $+1 \to 0$ | $8.00 \pm 0.03$ | `N` | Thurlkill et al., 2006 |

### Methodological Notes
* **Arginine $pK_a$:** Traditional tools often retain $12.0$–$12.5$ for legacy consistency. `pHLUX` adopts the NMR-revised $13.8 \pm 0.1$ value from Fitch et al. (2015), reflecting the extreme stability of the protonated guanidinium cation across physiological SOMA and ROSA pH ranges.
* **Resonance-Delocalized Groups:** Where charge is shared across symmetric heteroatoms (`ASP`, `GLU`, `HIS`, `ARG`, `CTER`), the 3D charge position is represented by the geometric midpoint of the specified atoms.
* **Disulfide Bridges (v0.1 Scope):** Cysteine residues participating in disulfide bonds (`S-S` distance $< 2.5\text{ \AA}$) are non-titratable and will be excluded during structural parsing.

---

## 2. Fractional Charge Model (Henderson–Hasselbalch)

For a compartment at $\text{pH}$, the fractional net charge $q$ of an isolated group with intrinsic $pK_a$ is computed as:

* **Acidic groups** (`ASP`, `GLU`, `CYS`, `TYR`, `CTER`):
  $$q_{\text{acid}}(\text{pH}) = \frac{-1}{1 + 10^{pK_a - \text{pH}}}$$

* **Basic groups** (`HIS`, `LYS`, `ARG`, `NTER`):
  $$q_{\text{base}}(\text{pH}) = \frac{+1}{1 + 10^{\text{pH} - pK_a}}$$

---

## 3. Chain Termini Policy (Graceful Fallback)

Experimental PDB files frequently contain unresolved terminal regions due to crystallographic disorder:

1. **N-terminus (`NTER`):** Assigned to the backbone `N` atom of the first resolved standard residue in each chain. *(Known v0.1 caveat: truncated N-termini are not cross-checked against `SEQRES`/`MISSING` headers until v0.2.)*
2. **C-terminus (`CTER`):** Requires both `O` and `OXT` atoms on the last resolved residue of a chain to compute their geometric midpoint. If `OXT` is absent, the parser emits a warning and **skips** the C-terminal charge to avoid placing a false carboxylate on a truncated chain.

---

## 4. References

1. Thurlkill, R. L., Grimsley, G. R., Scholtz, J. M., & Pace, C. N. (2006). *pK values of the ionizable groups of proteins.* Protein Science, 15(5), 1214–1218. https://doi.org/10.1110/ps.051840806
2. Fitch, C. A., Platzer, G., Okon, M., Garcia-Moreno, B. E., & McIntosh, L. P. (2015). *Arginine: Its $pK_a$ value revisited.* Protein Science, 24(5), 752–761. https://doi.org/10.1002/pro.2647
