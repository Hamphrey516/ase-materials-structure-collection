 
"""
RUTILE TiO2 — CRYSTALLOGRAPHIC STRUCTURE CONSTRUCTION
=====================================================

This script constructs the conventional tetragonal unit cell of
rutile titanium dioxide using the Atomic Simulation Environment (ASE).

CRYSTALLOGRAPHIC MODEL
----------------------
Crystal system:       Tetragonal
Space group:          P4_2/mnm (No. 136)
Titanium Wyckoff site: 2a
Oxygen Wyckoff site:   4f

The atomic coordinates are constructed from the Wyckoff positions
of the experimental crystallographic model.

EXPERIMENTAL REFERENCE
----------------------
Abrahams, S. C. and Bernstein, J. L. (1971).

"Rutile: Normal Probability Plot Analysis and Accurate Measurement
of Crystal Structure."

Journal of Chemical Physics, 55(7), 3206–3211.

DOI: https://doi.org/10.1063/1.1676569
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import spglib

from ase import Atoms
from ase.io import write, read
from ase.neighborlist import neighbor_list


# ============================================================
# 1. EXPERIMENTAL CRYSTALLOGRAPHIC PARAMETERS
# ============================================================

# Experimental lattice parameters in angstroms (Å).
# Rutile has a tetragonal unit cell: a = b != c.

a = 4.593659
c = 2.958682

# Internal oxygen positional parameter.
# This determines the positions of oxygen within the unit cell.

u = 0.30479

EXPECTED_SPACE_GROUP = "P4_2/mnm"
EXPECTED_SPACE_GROUP_NUMBER = 136


# ============================================================
# 2. CONSTRUCT THE TETRAGONAL UNIT CELL
# ============================================================

# Three mutually perpendicular lattice vectors.
# The cell angles are all 90 degrees.

cell = [
    [a, 0, 0],
    [0, a, 0],
    [0, 0, c]
]


# ============================================================
# 3. WYCKOFF POSITIONS AND FRACTIONAL COORDINATES
# ============================================================

# Space group P4_2/mnm (No. 136).
#
# Titanium occupies Wyckoff position 2a.
# The multiplicity of 2 means that two symmetry-equivalent
# titanium positions occur in the conventional unit cell.

ti_positions = [
    [0, 0, 0],
    [0.5, 0.5, 0.5]
]

# Oxygen occupies Wyckoff position 4f.
#
# The multiplicity of 4 gives four symmetry-equivalent
# oxygen positions.
#
# Starting from the internal parameter u, the four positions
# are generated using the symmetry of the space group.
#
# Negative fractional coordinates are permitted because
# the crystal is periodic.

oxygen_positions = [
    [u, u, 0],
    [-u, -u, 0],
    [0.5 + u, 0.5 - u, 0.5],
    [0.5 - u, 0.5 + u, 0.5]
]


# ============================================================
# 4. CONSTRUCT THE ATOMIC STRUCTURE USING ASE
# ============================================================

# Assign chemical symbols to the fractional coordinates.

symbols = (
    ["Ti"] * len(ti_positions)
    + ["O"] * len(oxygen_positions)
)

scaled_positions = ti_positions + oxygen_positions

# Construct the periodic atomic structure.

tio2 = Atoms(
    symbols=symbols,
    scaled_positions=scaled_positions,
    cell=cell,
    pbc=True
)

print("\n" + "=" * 60)
print("RUTILE TiO2 — STRUCTURE CONSTRUCTION")
print("=" * 60)

print("Chemical formula:", tio2.get_chemical_formula())
print("Number of atoms:", len(tio2))
print("Lattice parameters:")
print(f"  a = {a:.6f} Å")
print(f"  b = {a:.6f} Å")
print(f"  c = {c:.6f} Å")
print(f"  u = {u:.5f}")


# ============================================================
# 5. BASIC STRUCTURAL VALIDATION
# ============================================================

assert len(tio2) == 6, "Unexpected number of atoms."
assert tio2.get_chemical_formula() == "O4Ti2"
assert tio2.pbc.all(), "Periodic boundary conditions are missing."

print("\nBasic structural checks: PASSED")


# ============================================================
# 6. CRYSTALLOGRAPHIC SYMMETRY VERIFICATION
# ============================================================

# spglib examines the atomic arrangement and identifies
# the symmetry operations that preserve the structure.
#
# Fractional coordinates are wrapped into the conventional
# unit cell for symmetry analysis.

cell_data = (
    tio2.cell,
    tio2.get_scaled_positions(wrap=True),
    tio2.numbers
)

dataset = spglib.get_symmetry_dataset(
    cell_data,
    symprec=1e-5
)

if dataset is None:
    raise RuntimeError("Could not identify crystal symmetry.")

print("\nCRYSTALLOGRAPHIC SYMMETRY")
print("Space group:", dataset.international)
print("Space group number:", dataset.number)
print("Crystal system: Tetragonal")

assert dataset.number == EXPECTED_SPACE_GROUP_NUMBER, (
    "Space group verification failed."
)

print("Space group verification: PASSED")


# ============================================================
# 7. COORDINATION ENVIRONMENT AND Ti-O BOND DISTANCES
# ============================================================

# Rutile titanium is surrounded by six oxygen atoms,
# forming a slightly distorted TiO6 octahedral environment.
#
# Oxygen atoms are coordinated by three titanium atoms.
#
# A 2.10 Å cutoff captures the six nearest Ti-O neighbours
# while excluding more distant neighbours.

cutoff = 2.10

i_indices, j_indices, distances = neighbor_list(
    "ijd",
    tio2,
    cutoff
)

chemical_symbols = tio2.get_chemical_symbols()

ti_indices = [
    index for index, symbol in enumerate(chemical_symbols)
    if symbol == "Ti"
]

o_indices = [
    index for index, symbol in enumerate(chemical_symbols)
    if symbol == "O"
]

print("\nCOORDINATION ANALYSIS")

# Count oxygen neighbours around each titanium atom.

for ti_index in ti_indices:
    neighbours = [
        j for i, j in zip(i_indices, j_indices)
        if i == ti_index and chemical_symbols[j] == "O"
    ]

    print(
        f"Ti atom {ti_index}: "
        f"{len(neighbours)} oxygen neighbours"
    )

    assert len(neighbours) == 6

# Count titanium neighbours around each oxygen atom.

for o_index in o_indices:
    neighbours = [
        j for i, j in zip(i_indices, j_indices)
        if i == o_index and chemical_symbols[j] == "Ti"
    ]

    print(
        f"O atom {o_index}: "
        f"{len(neighbours)} titanium neighbours"
    )

    assert len(neighbours) == 3

# Extract Ti-O bond distances around the first titanium atom.
# Periodic images are included by ASE's neighbour-list algorithm.

first_ti = ti_indices[0]

ti_o_distances = [
    distance
    for i, j, distance in zip(i_indices, j_indices, distances)
    if i == first_ti and chemical_symbols[j] == "O"
]

ti_o_distances = np.sort(ti_o_distances)

print("\nTi-O bond distances around the first Ti atom:")

for distance in ti_o_distances:
    print(f"  {distance:.4f} Å")

# The rutile TiO6 octahedron has two distinct bond-length groups.
rounded_distances, multiplicities = np.unique(
    np.round(ti_o_distances, 4),
    return_counts=True
)

print("\nTi-O bond-length groups:")

for distance, count in zip(rounded_distances, multiplicities):
    print(f"  {count} bonds at {distance:.4f} Å")

assert len(ti_o_distances) == 6

print("\nCoordination and bond-distance checks: PASSED")


# ============================================================
# 8. EXPORT THE CRYSTAL STRUCTURE AS A CIF FILE
# ============================================================

# Determine the project directories relative to this script.

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent

STRUCTURES_DIR = PROJECT_DIR / "structures"
STRUCTURES_DIR.mkdir(parents=True, exist_ok=True)

cif_path = STRUCTURES_DIR / "TiO2_rutile.cif"

write(cif_path, tio2, format="cif")

print("\nCIF exported to:")
print(cif_path)

# Read the CIF back into ASE to verify the exported structure.

tio2_reconstructed = read(cif_path)

assert len(tio2_reconstructed) == len(tio2)
assert tio2_reconstructed.get_chemical_formula() == "O4Ti2"
print("CIF reconstruction: PASSED")


# ============================================================
# 9. GENERATE THE STRUCTURAL VISUALIZATION
# ============================================================

FIGURES_DIR = PROJECT_DIR / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

figure_path = FIGURES_DIR / "TiO2_rutile.png"

# Wrap a copy of the structure so all atoms are displayed
# inside the conventional unit cell.

visual_structure = tio2.copy()
visual_structure.wrap()

positions = visual_structure.get_positions()
visual_symbols = visual_structure.get_chemical_symbols()

fig = plt.figure(figsize=(9, 8))
ax = fig.add_subplot(111, projection="3d")

# Separate titanium and oxygen atoms for visualization.

for element, color, size in [
    ("Ti", "#6C8EBF", 180),
    ("O", "#D9534F", 110)
]:

    indices = [
        index for index, symbol in enumerate(visual_symbols)
        if symbol == element
    ]

    element_positions = positions[indices]

    ax.scatter(
        element_positions[:, 0],
        element_positions[:, 1],
        element_positions[:, 2],
        color=color,
        s=size,
        label=element,
        edgecolors="black",
        linewidths=0.6,
        depthshade=True
    )

# Draw the 12 edges of the tetragonal unit cell.

corners = np.array([
    [0, 0, 0],
    [a, 0, 0],
    [a, a, 0],
    [0, a, 0],
    [0, 0, c],
    [a, 0, c],
    [a, a, c],
    [0, a, c]
])

edges = [
    (0, 1), (1, 2), (2, 3), (3, 0),
    (4, 5), (5, 6), (6, 7), (7, 4),
    (0, 4), (1, 5), (2, 6), (3, 7)
]

for start, end in edges:
    ax.plot(
        *zip(corners[start], corners[end]),
        color="gray",
        linewidth=1.0,
        alpha=0.7
    )

ax.set_xlabel("x (Å)")
ax.set_ylabel("y (Å)")
ax.set_zlabel("z (Å)")

ax.set_title(
    "Rutile TiO2 — Tetragonal Unit Cell\n"
    "Space group P4_2/mnm (No. 136)"
)

ax.set_xlim(0, a)
ax.set_ylim(0, a)
ax.set_zlim(0, c)

ax.set_box_aspect((a, a, c))
ax.legend(title="Elements")

plt.tight_layout()
plt.savefig(figure_path, dpi=300, bbox_inches="tight")
plt.close()

print("\nStructural figure exported to:")
print(figure_path)


# ============================================================
# 10. FINAL VALIDATION
# ============================================================

print("\n" + "=" * 60)
print("FINAL VALIDATION: PASSED")
print("=" * 60)

print("Structure: Rutile TiO2")
print("Space group: P4_2/mnm (No. 136)")
print("Atoms: 6")
print("Coordination: Ti = 6, O = 3")
print("CIF:", cif_path.name)
print("Figure:", figure_path.name)
