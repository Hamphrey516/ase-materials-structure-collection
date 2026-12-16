
"""
O3-NaCoO2 — Layered Sodium Cobalt Oxide
========================================

Crystal structure construction and validation using ASE.

Experimental reference:
Takahashi, Y., Gotoh, Y., & Akimoto, J. (2003).
"Single-crystal growth, crystal and electronic structure of NaCoO2."
Journal of Solid State Chemistry, 172, 22–26.

DOI: https://doi.org/10.1016/S0022-4596(02)00042-7

Structure:
- Crystal system: Trigonal
- Space group: R-3m (No. 166)
- Cell representation: Hexagonal conventional cell
- Structure type: O3 layered oxide
- Formula units per conventional cell: 3
- Total atoms: 12

Independent atomic positions:
- Na: 3a (0, 0, 0)
- Co: 3b (0, 0, 1/2)
- O:  6c (0, 0, z)

Oxygen positional parameter:
z = 0.23023

The conventional hexagonal cell is constructed using the
space-group symmetry operations of R-3m.
"""

from pathlib import Path
from collections import Counter

import numpy as np
import matplotlib.pyplot as plt

from ase.spacegroup import crystal
from ase.io import write, read
from ase.neighborlist import neighbor_list

import spglib


# ============================================================
# 1. PROJECT PATHS
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

STRUCTURES_DIR = ROOT / "structures"
FIGURES_DIR = ROOT / "figures"

STRUCTURES_DIR.mkdir(exist_ok=True)
FIGURES_DIR.mkdir(exist_ok=True)


# ============================================================
# 2. EXPERIMENTAL CRYSTALLOGRAPHIC PARAMETERS
# ============================================================

# Lattice parameters (Angstrom)
a = 2.8897
c = 15.609

alpha = 90.0
beta = 90.0
gamma = 120.0

# Independent oxygen fractional coordinate
z_oxygen = 0.23023

# Space group
spacegroup_number = 166

cell_parameters = (
    a, a, c,
    alpha, beta, gamma
)

# Independent atomic positions in fractional coordinates
symbols = ["Na", "Co", "O"]

basis = [
    (0.0, 0.0, 0.0),          # Na: Wyckoff 3a
    (0.0, 0.0, 0.5),          # Co: Wyckoff 3b
    (0.0, 0.0, z_oxygen),     # O:  Wyckoff 6c
]


# ============================================================
# 3. CONSTRUCT THE CRYSTAL STRUCTURE
# ============================================================

print("\n" + "=" * 65)
print("O3-NaCoO2 — STRUCTURE CONSTRUCTION")
print("=" * 65)

nacoo2 = crystal(
    symbols=symbols,
    basis=basis,
    spacegroup=spacegroup_number,
    cellpar=cell_parameters,
    primitive_cell=False,
)

print("\nSTRUCTURE INFORMATION")
print("-" * 40)

print(f"Chemical composition: Na3Co3O6")
print(f"ASE chemical formula: {nacoo2.get_chemical_formula()}")
print(f"Number of atoms: {len(nacoo2)}")
print(f"Space group requested: R-3m ({spacegroup_number})")
print(f"Cell lengths (Å): {nacoo2.cell.lengths()}")
print(f"Cell angles (degrees): {nacoo2.cell.angles()}")
print(f"Cell volume (Å³): {nacoo2.get_volume():.4f}")

# Verify composition
composition = Counter(nacoo2.get_chemical_symbols())

expected_composition = {
    "Na": 3,
    "Co": 3,
    "O": 6,
}

assert composition == expected_composition
assert len(nacoo2) == 12

print("\nBasic composition checks: PASSED")


# ============================================================
# 4. CRYSTALLOGRAPHIC SYMMETRY VALIDATION
# ============================================================

print("\n" + "=" * 65)
print("SYMMETRY VALIDATION")
print("=" * 65)

cell = (
    nacoo2.cell.array,
    nacoo2.get_scaled_positions(),
    nacoo2.get_atomic_numbers(),
)

symmetry = spglib.get_symmetry_dataset(
    cell,
    symprec=1e-3,
)

if symmetry is None:
    raise RuntimeError("Spglib could not identify the crystal symmetry.")

print(f"Identified space group: {symmetry.international}")
print(f"Space group number: {symmetry.number}")
print(f"Crystal symmetry: {symmetry.pointgroup}")

assert symmetry.number == 166

print("\nSpace-group validation: PASSED")


# ============================================================
# 5. COORDINATION ANALYSIS
# ============================================================

print("\n" + "=" * 65)
print("LOCAL COORDINATION ANALYSIS")
print("=" * 65)

# The cutoff captures the nearest Na-O and Co-O coordination shells.
cutoff = 2.6

i_indices, j_indices, distances = neighbor_list(
    "ijd",
    nacoo2,
    cutoff,
)

chemical_symbols = nacoo2.get_chemical_symbols()

coordination = {
    index: []
    for index in range(len(nacoo2))
}

for i, j, distance in zip(
    i_indices,
    j_indices,
    distances,
):
    central_atom = chemical_symbols[i]
    neighbour_atom = chemical_symbols[j]

    if central_atom in ("Na", "Co") and neighbour_atom == "O":
        coordination[i].append(float(distance))


# Check sodium and cobalt coordination
na_distances = []
co_distances = []

for index, atom in enumerate(nacoo2):
    if atom.symbol == "Na":
        neighbours = coordination[index]
        na_distances.extend(neighbours)

        print(
            f"Na atom {index + 1}: "
            f"{len(neighbours)} oxygen neighbours"
        )

        assert len(neighbours) == 6

    elif atom.symbol == "Co":
        neighbours = coordination[index]
        co_distances.extend(neighbours)

        print(
            f"Co atom {index + 1}: "
            f"{len(neighbours)} oxygen neighbours"
        )

        assert len(neighbours) == 6


print("\nBOND DISTANCES")
print("-" * 40)

print(
    f"Mean Co-O distance: "
    f"{np.mean(co_distances):.4f} Å"
)

print(
    f"Mean Na-O distance: "
    f"{np.mean(na_distances):.4f} Å"
)

print("\nExperimental reference distances:")
print("Co-O: approximately 1.9411 Å")
print("Na-O: approximately 2.3181 Å")

print("\nCoordination validation: PASSED")


# ============================================================
# 6. WYCKOFF POSITION INFORMATION
# ============================================================

print("\n" + "=" * 65)
print("WYCKOFF POSITION ANALYSIS")
print("=" * 65)

wyckoffs = symmetry.wyckoffs

for element in ("Na", "Co", "O"):
    letters = [
        wyckoffs[index]
        for index, symbol in enumerate(chemical_symbols)
        if symbol == element
    ]

    print(
        f"{element}: "
        f"Wyckoff positions = {sorted(set(letters))}, "
        f"multiplicity = {len(letters)}"
    )


# ============================================================
# 7. EXPORT CONVENTIONAL CELL AS CIF
# ============================================================

print("\n" + "=" * 65)
print("CIF EXPORT AND ROUND-TRIP VALIDATION")
print("=" * 65)

cif_path = STRUCTURES_DIR / "NaCoO2_O3.cif"

write(
    cif_path,
    nacoo2,
)

print(f"CIF exported: {cif_path}")

# Read the CIF back into ASE
reconstructed = read(cif_path)

reconstructed_composition = Counter(
    reconstructed.get_chemical_symbols()
)

assert len(reconstructed) == 12
assert reconstructed_composition == expected_composition

assert np.allclose(
    reconstructed.cell.lengths(),
    nacoo2.cell.lengths(),
    atol=1e-4,
)

print("Reconstructed formula:", reconstructed.get_chemical_formula())
print("Reconstructed atom count:", len(reconstructed))

print("\nCIF round-trip validation: PASSED")


# ============================================================
# 8. STRUCTURE VISUALIZATION
# ============================================================

print("\n" + "=" * 65)
print("STRUCTURE VISUALIZATION")
print("=" * 65)

# Repeat the conventional cell in the basal plane.
# This makes the layered arrangement easier to see.
visual_structure = nacoo2.repeat((2, 2, 1))

positions = visual_structure.get_positions()
visual_symbols = visual_structure.get_chemical_symbols()

colors = {
    "Na": "#8E63CE",
    "Co": "#2878B5",
    "O": "#D94B45",
}

sizes = {
    "Na": 100,
    "Co": 85,
    "O": 45,
}

fig = plt.figure(figsize=(11, 9))
ax = fig.add_subplot(111, projection="3d")

for element in ("Na", "Co", "O"):

    selected = [
        index
        for index, symbol in enumerate(visual_symbols)
        if symbol == element
    ]

    ax.scatter(
        positions[selected, 0],
        positions[selected, 1],
        positions[selected, 2],
        color=colors[element],
        s=sizes[element],
        label=element,
        depthshade=True,
        edgecolors="black",
        linewidths=0.3,
    )


# Draw the edges of the 2 x 2 x 1 supercell
vectors = visual_structure.cell.array

corners = np.array([
    [0, 0, 0],
    vectors[0],
    vectors[1],
    vectors[2],
    vectors[0] + vectors[1],
    vectors[0] + vectors[2],
    vectors[1] + vectors[2],
    vectors[0] + vectors[1] + vectors[2],
])

edges = [
    (0, 1), (0, 2), (0, 3),
    (1, 4), (1, 5),
    (2, 4), (2, 6),
    (3, 5), (3, 6),
    (4, 7), (5, 7), (6, 7),
]

for start, end in edges:
    ax.plot(
        *zip(corners[start], corners[end]),
        color="gray",
        linewidth=0.8,
        alpha=0.6,
    )


ax.set_xlabel("X (Å)")
ax.set_ylabel("Y (Å)")
ax.set_zlabel("Z / stacking direction (Å)")

ax.set_title(
    "O3-NaCoO2 Layered Crystal Structure\n"
    "R-3m | Hexagonal Conventional Cell"
)

ax.legend(title="Atomic species")

ax.view_init(elev=12, azim=-90)

ax.set_box_aspect((
    np.ptp(positions[:, 0]),
    np.ptp(positions[:, 1]),
    np.ptp(positions[:, 2]),
))

plt.tight_layout()

figure_path = FIGURES_DIR / "NaCoO2_O3.png"

plt.savefig(
    figure_path,
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)

print(f"Structure figure exported: {figure_path}")


# ============================================================
# 9. FINAL VALIDATION SUMMARY
# ============================================================

print("\n" + "=" * 65)
print("FINAL VALIDATION SUMMARY")
print("=" * 65)

print("Composition:              PASSED")
print("Atom count:               PASSED")
print("Space group R-3m:         PASSED")
print("Na octahedral coordination: PASSED")
print("Co octahedral coordination: PASSED")
print("CIF round-trip:            PASSED")
print("Structure visualization:  EXPORTED")

print("\nFINAL VALIDATION: PASSED")
print("=" * 65)
