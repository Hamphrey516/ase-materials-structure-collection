# O3-NaCoO₂: Layered Sodium-Ion Battery Cathode Structure

## 1. Overview

This project constructs and validates the crystal structure of **O3-type sodium cobalt oxide (NaCoO₂)** using the Atomic Simulation Environment (ASE).

NaCoO₂ is a layered transition-metal oxide relevant to sodium-ion battery research. Its structure consists of cobalt oxide layers separated by sodium-containing interlayer regions. This arrangement makes it a useful structural model for understanding layered sodium-ion cathode materials.

The structure is constructed using experimentally reported crystallographic parameters and the space-group symmetry of \(R\bar{3}m\) (No. 166).

## 2. Crystallographic Information

| Property | Value |
|---|---|
| Chemical formula | NaCoO₂ |
| Structure type | O3 layered oxide |
| Crystal system | Trigonal |
| Space group | \(R\bar{3}m\) (No. 166) |
| Cell representation | Hexagonal conventional cell |
| Lattice parameter \(a\) | 2.8897 Å |
| Lattice parameter \(b\) | 2.8897 Å |
| Lattice parameter \(c\) | 15.609 Å |
| \(\alpha,\beta,\gamma\) | 90°, 90°, 120° |
| Oxygen positional parameter | \(z=0.23023\) |
| Formula units per conventional cell | 3 |
| Total atoms | 12 |

### Independent Atomic Positions

The structure is defined by three independent crystallographic sites:

| Element | Wyckoff position | Fractional coordinates |
|---|---|---|
| Na | 3a | (0, 0, 0) |
| Co | 3b | (0, 0, ½) |
| O | 6c | (0, 0, 0.23023) |

The space-group symmetry generates the remaining equivalent atomic positions.

The resulting conventional hexagonal cell contains:

- 3 sodium atoms
- 3 cobalt atoms
- 6 oxygen atoms

This gives a total composition of \(\mathrm{Na_3Co_3O_6}\), equivalent to three formula units of NaCoO₂.

## 3. Understanding the O3 Structure

The O3 designation describes two important structural characteristics:

- **O:** Sodium occupies octahedrally coordinated sites.
- **3:** The structure has a three-layer repeating stacking sequence of transition-metal oxide slabs.

The structure consists of cobalt oxide layers built from edge-sharing CoO₆ octahedra. Sodium occupies octahedral coordination sites in the interlayer regions.

The stacking direction is parallel to the crystallographic \(c\)-axis, which is considerably longer than the in-plane lattice parameters.

This layered arrangement is important in sodium-ion battery research because sodium ions can be extracted from and inserted into the interlayer regions during electrochemical operation.

## 4. Computational Construction Using ASE

The structure was constructed using ASE's `crystal()` function.

The construction uses:

- The experimental lattice parameters.
- The independent fractional atomic coordinates.
- Space group \(R\bar{3}m\) (No. 166).
- The conventional hexagonal cell setting.

The oxygen positional parameter \(z\) determines the oxygen positions along the stacking direction and influences the internal geometry of the cobalt–oxygen coordination environment.

The conventional cell was retained using `primitive_cell=False`, allowing the three formula units and layered stacking arrangement to be represented explicitly.

## 5. Structural Validation

The generated structure was subjected to several validation checks.

### Space-group verification

The `spglib` library independently identified the generated structure as:

\[
R\bar{3}m \quad \text{(No. 166)}
\]

### Wyckoff positions

The generated atomic sites were verified against the expected crystallographic multiplicities:

| Element | Wyckoff letter | Multiplicity |
|---|---|---:|
| Na | a | 3 |
| Co | b | 3 |
| O | c | 6 |

### Coordination analysis

Neighbour analysis confirmed octahedral coordination around both sodium and cobalt:

| Coordination environment | Number of oxygen neighbours |
|---|---:|
| Na–O | 6 |
| Co–O | 6 |

The calculated mean bond distances were:

| Bond | Calculated distance | Experimental reference |
|---|---:|---:|
| Co–O | 1.9411 Å | 1.9411 Å |
| Na–O | 2.3181 Å | 2.3181 Å |

The close agreement with the reported experimental values supports the accuracy of the constructed structure.

### CIF round-trip validation

The generated structure was exported in CIF format and subsequently read back using ASE.

The reconstructed structure retained:

- The expected 12 atoms.
- The correct elemental composition.
- The original lattice dimensions.

All implemented validation checks passed.

## 6. Generated Files

The project generates the following outputs:

| File | Description |
|---|---|
| `scripts/05_nacoo2.py` | Structure construction and validation script |
| `structures/NaCoO2_O3.cif` | Generated crystallographic information file |
| `figures/NaCoO2_O3.png` | Three-dimensional structural visualization |

## 7. Relevance to Sodium-Ion Battery Research

O3-NaCoO₂ provides a useful structural model for studying layered sodium transition-metal oxides.

Its structure illustrates several important concepts in battery materials science:

- Octahedral coordination of sodium ions.
- Edge-sharing transition-metal oxide octahedra.
- Layered crystal architectures.
- Crystallographic stacking along the \(c\)-axis.
- The relationship between atomic positions, coordination environments and crystal symmetry.

During sodium extraction and insertion, the sodium content and potentially the crystal structure can change. These structural changes are important when investigating cathode stability, phase transitions and ion transport.

This project establishes the ideal stoichiometric O3-NaCoO₂ structure as a starting point for further computational materials studies. It does not, by itself, calculate electrochemical voltage, diffusion barriers or cycling performance.

## 8. Experimental Reference

Takahashi, Y., Gotoh, Y., & Akimoto, J. (2003). *Single-crystal growth, crystal and electronic structure of NaCoO₂*. Journal of Solid State Chemistry, **172**, 22–26.

https://doi.org/10.1016/S0022-4596(02)00042-7

The lattice parameters and atomic coordinates used in this construction are based on this experimental crystallographic study.

---

**Project:** ASE Materials Structure Collection  
**Structure:** O3-NaCoO₂  
**Tools:** Python, ASE, spglib, NumPy and Matplotlib  
**Validation status:** All implemented structural checks passed.