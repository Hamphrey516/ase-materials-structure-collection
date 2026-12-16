
"""
ZnS — Zinc blende crystal structure
------------------------------------
Constructs and validates the conventional cubic unit cell
of zinc sulfide in the zinc blende (sphalerite) structure.

Experimental lattice parameter: 5.4093 Å

Structure:
    Crystal system: Cubic
    Space group: F-43m (No. 216)
    Coordination: 4:4 (tetrahedral)
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import spglib

from ase import Atoms
from ase.build import bulk
from ase.io import write, read
from ase.neighborlist import neighbor_list


# --------------------------------------------------
# 1. Project paths and structural parameters
# --------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parents[1]

STRUCTURES_DIR = PROJECT_ROOT / "structures"
FIGURES_DIR = PROJECT_ROOT / "figures"

STRUCTURES_DIR.mkdir(exist_ok=True)
FIGURES_DIR.mkdir(exist_ok=True)

a = 5.4093  # Experimental lattice parameter (Å)


# --------------------------------------------------
# 2. Construct zinc blende ZnS
# --------------------------------------------------

zns = bulk(
    "ZnS",
    crystalstructure="zincblende",
    a=a,
    cubic=True
)

print("STRUCTURE INFORMATION")
print("---------------------")
print("Chemical formula:", zns.get_chemical_formula())
print("Number of atoms:", len(zns))
print("Cell parameters:", zns.cell.cellpar())


# --------------------------------------------------
# 3. Basic structural validation
# --------------------------------------------------

symbols = zns.get_chemical_symbols()

assert len(zns) == 8, "Expected 8 atoms in conventional cell."
assert symbols.count("Zn") == 4
assert symbols.count("S") == 4
assert np.all(zns.pbc), "Periodic boundary conditions must be enabled."

assert np.allclose(zns.cell.lengths(), [a, a, a])
assert np.allclose(zns.cell.angles(), [90, 90, 90])

print("\nBasic structural checks: PASSED")


# --------------------------------------------------
# 4. Space group verification
# --------------------------------------------------

cell = (
    zns.cell,
    zns.get_scaled_positions(),
    zns.numbers
)

symmetry = spglib.get_symmetry_dataset(cell)

print("\nSYMMETRY")
print("--------")
print("Space group:", symmetry.international)
print("Space group number:", symmetry.number)

assert symmetry.number == 216
assert symmetry.international == "F-43m"

print("Space group verification: PASSED")


# --------------------------------------------------
# 5. Coordination analysis
# --------------------------------------------------

i, j, distances = neighbor_list(
    "ijd",
    zns,
    cutoff=2.6
)

coordination = np.zeros(len(zns), dtype=int)

for atom_i, atom_j in zip(i, j):
    if zns[atom_i].symbol != zns[atom_j].symbol:
        coordination[atom_i] += 1

print("\nCOORDINATION")
print("------------")

for index, atom in enumerate(zns):
    print(
        f"Atom {index} ({atom.symbol}): "
        f"{coordination[index]} neighbours"
    )

nearest_distance = distances.min()

print("\nZn-S nearest-neighbour distance:",
      nearest_distance, "Å")

expected_distance = np.sqrt(3) * a / 4

assert np.all(coordination == 4)
assert np.isclose(nearest_distance, expected_distance, atol=1e-5)

print("Tetrahedral coordination verification: PASSED")


# --------------------------------------------------
# 6. Export CIF
# --------------------------------------------------

cif_path = STRUCTURES_DIR / "ZnS_zincblende.cif"

write(cif_path, zns)

print("\nCIF exported to:", cif_path)


# --------------------------------------------------
# 7. Read CIF and validate reconstruction
# --------------------------------------------------

zns_reconstructed = read(cif_path)

reconstructed_symbols = zns_reconstructed.get_chemical_symbols()

assert len(zns_reconstructed) == 8
assert reconstructed_symbols.count("Zn") == 4
assert reconstructed_symbols.count("S") == 4

assert np.allclose(zns.cell, zns_reconstructed.cell)

print("CIF reconstruction successful.")


# --------------------------------------------------
# 8. Generate structural figure
# --------------------------------------------------

fig = plt.figure(figsize=(9, 8))
ax = fig.add_subplot(111, projection="3d")

colors = {
    "Zn": "royalblue",
    "S": "gold"
}

for symbol in ["Zn", "S"]:
    positions = zns.positions[
        np.array(symbols) == symbol
    ]

    ax.scatter(
        positions[:, 0],
        positions[:, 1],
        positions[:, 2],
        color=colors[symbol],
        s=180,
        label=symbol,
        edgecolors="black",
        linewidths=0.7,
        depthshade=True
    )

# Draw conventional cubic unit-cell edges
cell_vectors = np.array(zns.cell)
origin = np.zeros(3)

for vector in cell_vectors:
    ax.plot(
        [origin[0], vector[0]],
        [origin[1], vector[1]],
        [origin[2], vector[2]],
        color="black",
        linewidth=1.2
    )

for i in range(3):
    for j in range(i + 1, 3):
        endpoint = cell_vectors[i] + cell_vectors[j]

        ax.plot(
            [cell_vectors[i, 0], endpoint[0]],
            [cell_vectors[i, 1], endpoint[1]],
            [cell_vectors[i, 2], endpoint[2]],
            color="black",
            linewidth=1.2
        )

        ax.plot(
            [cell_vectors[j, 0], endpoint[0]],
            [cell_vectors[j, 1], endpoint[1]],
            [cell_vectors[j, 2], endpoint[2]],
            color="black",
            linewidth=1.2
        )

        ax.plot(
            [endpoint[0], cell_vectors.sum(axis=0)[0]],
            [endpoint[1], cell_vectors.sum(axis=0)[1]],
            [endpoint[2], cell_vectors.sum(axis=0)[2]],
            color="black",
            linewidth=1.2
        )

ax.set_title(
    "ZnS — Zinc Blende Structure\n"
    "F-43m (No. 216)",
    fontsize=14,
    pad=18
)

ax.set_xlabel("X (Å)")
ax.set_ylabel("Y (Å)")
ax.set_zlabel("Z (Å)")

ax.legend(title="Elements")
ax.set_box_aspect([1, 1, 1])

figure_path = FIGURES_DIR / "ZnS_zincblende.png"

plt.tight_layout()
plt.savefig(figure_path, dpi=300, bbox_inches="tight")
plt.show()

print("\nFigure exported to:", figure_path)


# --------------------------------------------------
# 9. Final validation
# --------------------------------------------------

print("\nFINAL VALIDATION: PASSED")
