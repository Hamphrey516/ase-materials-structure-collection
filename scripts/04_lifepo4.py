"""
LiFePO4 — Olivine crystal structure construction using ASE.

Crystal system : Orthorhombic
Space group    : Pnma (No. 62)
Structure      : Olivine
Conventional cell: 4 formula units (28 atoms)

Experimental structural parameters and fractional coordinates:
Hu, B. and Tao, G. (2015), Supporting Information, Table S1.
"Molecular Dynamics Simulations on Lithium Diffusion in LiFePO4:
The Effect of Anti-site Defects", Journal of Materials Chemistry A.

The structure is generated from the reported asymmetric-unit positions.
ASE applies the space-group symmetry operations to generate the full cell.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import spglib

from ase.spacegroup import crystal
from ase.io import write, read
from ase.neighborlist import neighbor_list


# ============================================================
# 1. PROJECT PATHS
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

STRUCTURES_DIR = ROOT / "structures"
FIGURES_DIR = ROOT / "figures"

STRUCTURES_DIR.mkdir(exist_ok=True)
FIGURES_DIR.mkdir(exist_ok=True)


# ============================================================
# 2. EXPERIMENTAL CRYSTAL PARAMETERS
# ============================================================

# Lattice parameters in Angstrom
a = 10.3377
b = 6.0112
c = 4.6950

cell_parameters = (a, b, c, 90, 90, 90)

# Fractional coordinates of the independent crystallographic sites.
#
# Li  : 4a
# Fe  : 4c
# P   : 4c
# O1  : 4c
# O2  : 4c
# O3  : 8d

symbols = ["Li", "Fe", "P", "O", "O", "O"]

basis = [
    (0.0000, 0.0000, 0.0000),  # Li, 4a
    (0.2822, 0.2500, 0.9738),  # Fe, 4c
    (0.0950, 0.2500, 0.4180),  # P, 4c
    (0.09713, 0.2500, 0.7428), # O1, 4c
    (0.4573, 0.2500, 0.2067),  # O2, 4c
    (0.1660, 0.0464, 0.2851),  # O3, 8d
]


# ============================================================
# 3. STRUCTURE CONSTRUCTION
# ============================================================

print("\n" + "=" * 60)
print("LiFePO4 — OLIVINE STRUCTURE CONSTRUCTION")
print("=" * 60)

lifepo4 = crystal(
    symbols=symbols,
    basis=basis,
    spacegroup=62,
    cellpar=cell_parameters,
    primitive_cell=False,
)

lifepo4.set_pbc(True)

print(f"Chemical formula: {lifepo4.get_chemical_formula()}")
print(f"Number of atoms : {len(lifepo4)}")
print(f"Cell parameters : a={a:.4f}, b={b:.4f}, c={c:.4f} Å")


# ============================================================
# 4. BASIC STRUCTURE VALIDATION
# ============================================================

expected_counts = {
    "Li": 4,
    "Fe": 4,
    "P": 4,
    "O": 16,
}

actual_counts = {
    element: lifepo4.get_chemical_symbols().count(element)
    for element in expected_counts
}

assert len(lifepo4) == 28, "Expected 28 atoms in the conventional cell."
assert actual_counts == expected_counts, (
    f"Unexpected composition: {actual_counts}"
)
assert lifepo4.pbc.all(), "Periodic boundary conditions must be enabled."

assert np.allclose(
    lifepo4.cell.lengths(),
    [a, b, c],
    atol=1e-5,
)

assert np.allclose(
    lifepo4.cell.angles(),
    [90, 90, 90],
    atol=1e-5,
)

print("\nBasic composition and unit-cell checks: PASSED")


# ============================================================
# 5. SPACE-GROUP VERIFICATION
# ============================================================

cell = (
    lifepo4.cell.array,
    lifepo4.get_scaled_positions(wrap=True),
    lifepo4.numbers,
)

symmetry = spglib.get_symmetry_dataset(cell, symprec=1e-3)

assert symmetry is not None, "spglib could not identify the symmetry."

space_group = symmetry.international
space_group_number = symmetry.number

print("\nCrystallographic symmetry")
print("-" * 40)
print(f"Space group      : {space_group}")
print(f"Space group No.  : {space_group_number}")
print("Crystal system   : Orthorhombic")

assert space_group_number == 62, (
    f"Expected Pnma (No. 62), found {space_group} ({space_group_number})."
)

print("Space-group verification: PASSED")


# ============================================================
# 6. COORDINATION ENVIRONMENTS
# ============================================================

# Calculate periodic interatomic distances.
i, j, distances = neighbor_list(
    "ijd",
    lifepo4,
    cutoff=3.0,
)

symbols_all = np.array(lifepo4.get_chemical_symbols())

# Count unlike-anion neighbours around each selected cation.
def count_neighbours(center, neighbour, cutoff):
    counts = []

    for atom_index, element in enumerate(symbols_all):
        if element != center:
            continue

        mask = (
            (i == atom_index)
            & (symbols_all[j] == neighbour)
            & (distances < cutoff)
        )

        counts.append(int(np.sum(mask)))

    return counts


fe_o = count_neighbours("Fe", "O", 2.5)
p_o = count_neighbours("P", "O", 1.8)
li_o = count_neighbours("Li", "O", 2.6)

print("\nCoordination analysis")
print("-" * 40)
print(f"Fe–O coordination numbers: {fe_o}")
print(f"P–O coordination numbers : {p_o}")
print(f"Li–O coordination numbers : {li_o}")

assert all(number == 6 for number in fe_o), (
    "Fe should have six oxygen neighbours."
)

assert all(number == 4 for number in p_o), (
    "P should have four oxygen neighbours."
)

assert all(number == 6 for number in li_o), (
    "Li should have six oxygen neighbours."
)

print("Coordination checks: PASSED")


# ============================================================
# 7. CIF EXPORT AND ROUND-TRIP VALIDATION
# ============================================================

cif_path = STRUCTURES_DIR / "LiFePO4_olivine.cif"

write(cif_path, lifepo4)

reconstructed = read(cif_path)

assert len(reconstructed) == 28
assert reconstructed.get_chemical_formula() == "Fe4Li4O16P4"

assert np.allclose(
    reconstructed.cell.array,
    lifepo4.cell.array,
    atol=1e-5,
)

print("\nCIF export and reconstruction")
print("-" * 40)
print(f"Exported: {cif_path}")
print("CIF round-trip validation: PASSED")


# ============================================================
# 8. STRUCTURE VISUALIZATION
# ============================================================

positions = lifepo4.get_positions()
elements = np.array(lifepo4.get_chemical_symbols())

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection="3d")

colors = {
    "Li": "#4C9BE8",
    "Fe": "#D9534F",
    "P": "#E5A33D",
    "O": "#8B8B8B",
}

sizes = {
    "Li": 65,
    "Fe": 100,
    "P": 85,
    "O": 45,
}

for element in ["Li", "Fe", "P", "O"]:
    mask = elements == element

    ax.scatter(
        positions[mask, 0],
        positions[mask, 1],
        positions[mask, 2],
        color=colors[element],
        s=sizes[element],
        label=element,
        depthshade=True,
        edgecolors="black",
        linewidths=0.35,
    )

ax.set_xlabel("x (Å)")
ax.set_ylabel("y (Å)")
ax.set_zlabel("z (Å)")

ax.set_title(
    "LiFePO$_4$ Olivine Structure\n"
    "Orthorhombic Pnma (No. 62)",
    pad=20,
)

ax.legend(title="Element")
ax.set_box_aspect((a, b, c))
ax.view_init(elev=25, azim=35)

plt.tight_layout()

figure_path = FIGURES_DIR / "LiFePO4_olivine.png"

plt.savefig(
    figure_path,
    dpi=300,
    bbox_inches="tight",
)

plt.close()

print(f"Structure figure exported: {figure_path}")


# ============================================================
# 9. FINAL SUMMARY
# ============================================================

print("\n" + "=" * 60)
print("FINAL VALIDATION: PASSED")
print("=" * 60)

print("Material          : LiFePO4")
print("Structure         : Olivine")
print("Crystal system    : Orthorhombic")
print("Space group       : Pnma (No. 62)")
print("Conventional cell : 4 formula units")
print("Total atoms       : 28")
print("Fe coordination   : Octahedral (6)")
print("P coordination    : Tetrahedral (4)")
print("Li coordination   : 6 oxygen neighbours")
print(f"CIF               : {cif_path.name}")
print(f"Figure            : {figure_path.name}")

print("=" * 60)
