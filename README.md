# ASE Materials Structure Collection

### Building, visualizing and validating crystal structures with Python and ASE

## Overview

This repository is a collection of experimentally informed crystal structures constructed and analyzed using the **Atomic Simulation Environment (ASE)**.

The project explores how crystallographic information—including lattice parameters, fractional atomic coordinates, symmetry operations and Wyckoff positions—can be translated into computational atomic structures.

Each structure is constructed using Python, subjected to crystallographic and geometric validation, and exported in Crystallographic Information File (CIF) format.

The collection progresses from simple inorganic crystal structures towards more complex functional materials, with a particular interest in layered transition-metal oxides relevant to sodium-ion battery research.

## Project Objectives

- Develop practical skills in computational crystallography using ASE.
- Understand crystal systems, space groups and Wyckoff positions.
- Construct crystal structures from experimentally reported crystallographic parameters.
- Investigate atomic coordination environments and interatomic distances.
- Verify structural symmetry using `spglib`.
- Generate CIF files and three-dimensional structural visualizations.
- Build a foundation for subsequent computational studies of energy materials.

## Structures

The repository currently contains five structures representing different crystallographic arrangements.

| No. | Material | Structure type | Space group | Atoms |
|---|---|---|---|---:|
| 01 | MgO | Rock salt | Fm-3m (225) | 8 |
| 02 | ZnS | Zinc blende | F-43m (216) | 8 |
| 03 | TiO₂ | Rutile | P4₂/mnm (136) | 6 |
| 04 | LiFePO₄ | Olivine | Pnma (62) | 28 |
| 05 | NaCoO₂ | O3 layered oxide | R-3m (166) | 12 |

### 01. Magnesium Oxide — Rock Salt

A cubic rock-salt structure used to explore conventional unit cells, face-centred cubic symmetry and octahedral coordination.

### 02. Zinc Sulfide — Zinc Blende

A cubic tetrahedrally coordinated structure demonstrating the relationship between two interpenetrating face-centred cubic sublattices.

### 03. Titanium Dioxide — Rutile

A tetragonal structure used to investigate internal positional parameters, Wyckoff positions and distorted TiO₆ octahedra.

### 04. Lithium Iron Phosphate — Olivine

An orthorhombic phosphate structure relevant to lithium-ion battery cathodes. Its construction introduces multiple independent atomic positions and symmetry-generated atomic sites.

### 05. Sodium Cobalt Oxide — O3 Layered Structure

A layered sodium transition-metal oxide with space group R-3m. The structure consists of edge-sharing CoO₆ octahedral layers separated by sodium-containing interlayer regions.

Its O3 stacking arrangement and octahedral sodium coordination make it a useful structural model for understanding layered sodium-ion battery cathode materials.

## Repository Organization

```text
ase-materials-structure-collection/
│
├── scripts/
│   ├── 01_mgo.py
│   ├── 02_zns.py
│   ├── 03_tio2.py
│   ├── 04_lifepo4.py
│   └── 05_nacoo2.py
│
├── structures/
│   ├── MgO.cif
│   ├── ZnS_zincblende.cif
│   ├── TiO2_rutile.cif
│   ├── LiFePO4_olivine.cif
│   └── NaCoO2_O3.cif
│
├── figures/
│   ├── MgO_rocksalt.png
│   ├── ZnS_zincblende.png
│   ├── TiO2_rutile.png
│   ├── LiFePO4_olivine.png
│   └── NaCoO2_O3.png
│
├── documentation/
│   ├── 04_LiFePO4_olivine.md
│   └── 05_NaCoO2_O3.md
│
└── README.md
```

## Methodology

Each structure follows a consistent computational workflow:

1. **Experimental parameter selection:** Obtain lattice parameters and atomic coordinates from crystallographic literature.
2. **Structure construction:** Use ASE to generate atomic structures from the specified lattice and symmetry information.
3. **Symmetry verification:** Use `spglib` to independently identify the resulting space group.
4. **Geometric analysis:** Examine coordination environments and relevant interatomic distances.
5. **CIF export:** Write the generated structure to CIF format.
6. **Round-trip validation:** Read the exported CIF back into ASE and verify composition, atom count and lattice dimensions.
7. **Visualization:** Generate three-dimensional structural figures using Matplotlib.

Different ASE construction methods are used depending on the crystal structure. These include built-in crystal prototypes, direct atomic construction and space-group-based generation.

## Technologies

| Tool | Application |
|---|---|
| Python | Programming and automation |
| ASE | Atomic structure construction and manipulation |
| spglib | Crystallographic symmetry identification |
| NumPy | Numerical operations |
| Matplotlib | Structural visualization |

## Running the Scripts

The scripts are designed to run independently.

Install the required Python packages:

```bash
pip install ase spglib numpy matplotlib
```

Run an individual structure script from the repository root:

```bash
python scripts/05_nacoo2.py
```

Each script generates its corresponding CIF file and structural figure in the `structures/` and `figures/` directories.

## Scientific Scope and Limitations

The structures in this collection are constructed using experimentally informed crystallographic parameters.

The validation procedures assess structural composition, symmetry, coordination environments, interatomic distances and CIF consistency.

The collection does not currently perform density functional theory calculations, energy minimization, molecular dynamics or electrochemical performance predictions.

These structures provide a foundation for future computational investigations of functional and energy-related materials.

## Future Directions

Potential extensions include:

- Construction of additional layered sodium transition-metal oxides.
- Comparison of O3 and P2 layered oxide structures.
- Investigation of mixed-transition-metal compositions.
- Exploration of sodium-site occupancy and structural changes.
- Preparation of structures for subsequent density functional theory calculations.

## References

Individual structure documentation contains the experimental references and crystallographic parameters used for each material.

## Author

**Hamphrey Tumusiime**

Computational Materials Science | Materials Informatics | Energy Materials

GitHub: [Hamphrey516](https://github.com/Hamphrey516)

---

*An evolving collection exploring the relationship between crystallographic structure, computational methods and functional materials.*