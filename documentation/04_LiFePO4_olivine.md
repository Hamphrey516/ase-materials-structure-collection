# 04 — LiFePO4: Olivine Crystal Structure

## 1. Overview

Lithium iron phosphate (LiFePO4) is a polyanionic cathode material used
in rechargeable lithium-ion batteries.

This structure collection entry reconstructs the olivine-type LiFePO4
crystal structure using the Atomic Simulation Environment (ASE).

| Property | Description |
|---|---|
| Material | LiFePO4 |
| Structure type | Olivine |
| Crystal system | Orthorhombic |
| Space group | Pnma |
| Space-group number | 62 |
| Conventional unit cell | 4 formula units |
| Total atoms | 28 |

## 2. Experimental structural reference

The lattice parameters and fractional coordinates used in the
construction are taken from the structural data reported in the
Supporting Information of:

Hu, B. and Tao, G. (2015).
"Molecular Dynamics Simulations on Lithium Diffusion in LiFePO4:
The Effect of Anti-site Defects."
Journal of Materials Chemistry A, 3, 20399–20407.

DOI: https://doi.org/10.1039/C5TA05062F

The structural parameters used are:

| Lattice parameter | Value |
|---|---:|
| a | 10.3377 Å |
| b | 6.0112 Å |
| c | 4.6950 Å |
| alpha | 90° |
| beta | 90° |
| gamma | 90° |

These parameters define an orthorhombic unit cell.

## 3. Independent atomic positions and Wyckoff sites

The Pnma structure is constructed from six independent crystallographic
sites. The fractional coordinates describe their positions within
the unit cell.

| Atom | Wyckoff site | x | y | z |
|---|---|---:|---:|---:|
| Li | 4a | 0.0000 | 0.0000 | 0.0000 |
| Fe | 4c | 0.2822 | 0.2500 | 0.9738 |
| P | 4c | 0.0950 | 0.2500 | 0.4180 |
| O1 | 4c | 0.09713 | 0.2500 | 0.7428 |
| O2 | 4c | 0.4573 | 0.2500 | 0.2067 |
| O3 | 8d | 0.1660 | 0.0464 | 0.2851 |

### Understanding the Wyckoff multiplicities

- 4a generates four equivalent positions in the conventional cell.
- Each 4c site generates four equivalent positions.
- 8d generates eight equivalent positions.

The total number of atoms is therefore:

4 + 4 + 4 + 4 + 4 + 8 = 28 atoms.

This gives the conventional-cell composition:

Li4Fe4P4O16 = 4(LiFePO4).

The Wyckoff labels are associated with the Pnma space group.
They describe the multiplicity and site symmetry of each
crystallographic position.

## 4. Structure construction using ASE

The structure is generated using ASE's `crystal()` function.

The three main crystallographic inputs are:

1. Space group: Pnma (No. 62).
2. Fractional coordinates: independent atomic positions from the reference.
3. Lattice parameters: experimental unit-cell dimensions.

The construction uses:

```python
lifepo4 = crystal(
    symbols=symbols,
    basis=basis,
    spacegroup=62,
    cellpar=cell_parameters,
    primitive_cell=False,
)
