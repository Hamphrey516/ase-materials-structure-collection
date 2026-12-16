
"""
MgO Rock-Salt Crystal Structure
================================

Constructs conventional cubic MgO using ASE.

Structural model:
- Prototype: Rock salt
- Space group: Fm-3m (No. 225)
- Lattice parameter: 4.21 Angstrom
- Conventional unit cell: 8 atoms (4 Mg + 4 O)

Outputs:
- structures/MgO.cif

Note:
The lattice parameter is a representative training value.
A documented experimental value should be cited before using
this structure for quantitative research.
"""

from pathlib import Path

import numpy as np
import spglib
import matplotlib.pyplot as plt

from ase.build import bulk
from ase.io import write, read
from ase.neighborlist import neighbor_list


# --------------------------------------------------
# 1. Define the structure
# --------------------------------------------------

a = 4.2115  #Lattice parameter in Angstrom

mgo = bulk(
    "MgO",
    crystalstructure="rocksalt",
    a=a,
    cubic=True
)


# --------------------------------------------------
# 2. Verify composition and periodicity
# --------------------------------------------------

assert len(mgo) == 8
assert mgo.get_chemical_symbols().count("Mg") == 4
assert mgo.get_chemical_symbols().count("O") == 4
assert np.all(mgo.pbc)

print("Composition:", mgo.get_chemical_formula())
print("Number of atoms:", len(mgo))


# --------------------------------------------------
# 3. Verify crystallographic symmetry
# --------------------------------------------------

cell = (
    mgo.cell,
    mgo.get_scaled_positions(),
    mgo.numbers
)

symmetry = spglib.get_symmetry_dataset(cell)

print("Space group:", symmetry.international)
print("Space group number:", symmetry.number)

assert symmetry.number == 225


# --------------------------------------------------
# 4. Verify nearest-neighbour coordination
# --------------------------------------------------

i, j = neighbor_list("ij", mgo, cutoff=3.0)

coordination = []

for atom_index, atom in enumerate(mgo):
    neighbours = [
        j[k]
        for k in range(len(i))
        if i[k] == atom_index
        and mgo[j[k]].symbol != atom.symbol
    ]

    coordination.append(len(neighbours))

assert all(number == 6 for number in coordination)

print("Coordination numbers:", coordination)
print("Mg-O coordination: 6:6")


# --------------------------------------------------
# 5. Export the CIF file
# --------------------------------------------------

project_dir = Path(__file__).resolve().parents[1]
structures_dir = project_dir / "structures"

structures_dir.mkdir(parents=True, exist_ok=True)

cif_path = structures_dir / "MgO.cif"

write(cif_path, mgo, format="cif")

print("CIF exported to:", cif_path)


# --------------------------------------------------
# 6. Read back and validate the CIF
# --------------------------------------------------

mgo_reconstructed = read(cif_path)

assert len(mgo_reconstructed) == 8
assert mgo_reconstructed.get_chemical_formula() == "Mg4O4"
assert np.allclose(mgo.cell, mgo_reconstructed.cell)


# --------------------------------------------------
# 7. Generate a structural visualization
# --------------------------------------------------

figures_dir = project_dir / "figures"
figures_dir.mkdir(parents=True, exist_ok=True)

fig = plt.figure(figsize=(8, 7))
ax = fig.add_subplot(111, projection="3d")

# Plot Mg and O atoms
for element, color, size in [
    ("Mg", "limegreen", 220),
    ("O", "red", 150)
]:
    positions = mgo.positions[
        [atom.symbol == element for atom in mgo]
    ]

    ax.scatter(
        positions[:, 0],
        positions[:, 1],
        positions[:, 2],
        color=color,
        s=size,
        edgecolors="black",
        label=element,
        depthshade=True
    )

# Draw the conventional cubic unit-cell boundaries
vertices = [
    (0, 0, 0), (a, 0, 0),
    (a, a, 0), (0, a, 0),
    (0, 0, a), (a, 0, a),
    (a, a, a), (0, a, a)
]

edges = [
    (0, 1), (1, 2), (2, 3), (3, 0),
    (4, 5), (5, 6), (6, 7), (7, 4),
    (0, 4), (1, 5), (2, 6), (3, 7)
]

for start, end in edges:
    p1 = vertices[start]
    p2 = vertices[end]

    ax.plot(
        [p1[0], p2[0]],
        [p1[1], p2[1]],
        [p1[2], p2[2]],
        color="black",
        linewidth=1
    )

ax.set_xlabel("X (Å)")
ax.set_ylabel("Y (Å)")
ax.set_zlabel("Z (Å)")

ax.set_title("Rock-Salt MgO Conventional Unit Cell")

ax.set_xlim(0, a)
ax.set_ylim(0, a)
ax.set_zlim(0, a)

ax.set_box_aspect((1, 1, 1))
ax.view_init(elev=25, azim=35)

ax.legend()

plt.tight_layout()

figure_path = figures_dir / "MgO_rocksalt.png"

plt.savefig(
    figure_path,
    dpi=300,
    bbox_inches="tight"
)

plt.show()
plt.close()

print("Structural figure saved to:", figure_path)


print("CIF reconstruction successful.")
print("Final validation: PASSED")
