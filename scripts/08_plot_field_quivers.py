#!/usr/bin/env python3
"""Visualize transverse B-field directions on physical plate 51."""

from pathlib import Path
import importlib.util

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

project = Path(__file__).resolve().parents[1]
data = project / "output/40kA_FINITE_FIELD_CANDIDATE_V2"
refs = project / "backups/REFERENCE_CODE_AND_GEOMETRY"
out = project / "plots"
out.mkdir(exist_ok=True)

with np.load(data / "axes_mm.npz") as a:
    x = a["x_mm"]
    y = a["y_mm"]
    z = a["z_mm"]
    plates = a["plate_at_z"]

B = np.load(data / "B_xyz_T.npy", mmap_mode="r")
P = np.load(data / "provenance.npy", mmap_mode="r")

with np.load(project / "validation/02_geometry_masks.npz") as a:
    steel = a["steel"]

# Physical plate 51 (zero-based index 50).
indices = np.flatnonzero(plates == 50)
iz = int(indices[len(indices) // 2])

# Reuse the preserved GDML geometry reader.
spec = importlib.util.spec_from_file_location(
    "geometry", refs / "gdml_geometry_audit.py"
)
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)

gdml = g.GDML(refs / "realigned_geometry.gdml")
if gdml.issues:
    raise RuntimeError(gdml.issues)

types = {n: gdml.target_info(n) for n in g.VOLUME_THICKNESS}

groups = {}
for p in gdml.placements():
    key = round(float(p["center_mm"][2]), 4)
    groups.setdefault(key, []).append(p)

layers = [groups[k] for k in sorted(groups)]
blocks = layers[50]

X, Y = np.meshgrid(x, y)
bx = np.asarray(B[iz, :, :, 0])
by = np.asarray(B[iz, :, :, 1])

# Only display field arrows inside GDML steel where
# a source or recovered field exists.
available = steel[iz] & (P[iz] != 0)

def draw(name, quarter=False):
    fig, ax = plt.subplots(figsize=(12, 8))

    # Draw exact GDML steel-block rectangles.
    for block in blocks:
        cx, cy, _ = block["center_mm"]
        sx, sy, _ = types[block["logical"]]["size_mm"]

        ax.add_patch(Rectangle(
            (cx - sx/2, cy - sy/2),
            sx, sy,
            facecolor="lightgray",
            edgecolor="black",
            alpha=0.22,
            linewidth=1.2
        ))

    # Sample arrows every 200 mm approximately.
    sampled = np.zeros_like(available, dtype=bool)
    sampled[::2, ::2] = True

    mask = available & sampled

    if quarter:
        mask &= (X >= 0) & (Y >= -1352.23)

    q = ax.quiver(
        X[mask], Y[mask],
        bx[mask], by[mask],
        by[mask],
        cmap="coolwarm",
        clim=(-2.5, 2.5),
        angles="xy",
        scale_units="xy",
        scale=0.006,
        pivot="middle",
        width=0.003
    )

    fig.colorbar(q, ax=ax, label="By (T)")

    ax.axvline(0, color="black", linestyle=":", alpha=0.6)
    ax.axhline(-1352.23, color="black", linestyle=":", alpha=0.35)

    if quarter:
        ax.set_xlim(0, 3800)
        ax.set_ylim(-1352.23, 1200)
    else:
        ax.set_xlim(-3900, 3900)
        ax.set_ylim(-3900, 1250)

    ax.set_aspect("equal")
    ax.set_xlabel("GDML global X (mm)")
    ax.set_ylabel("GDML global Y (mm)")
    ax.set_title(
        f"40 kA V2 | Plate 51 | Z={z[iz]:.1f} mm\n"
        + ("Positive-X, upper-Y quarter" if quarter else "Full transverse plate")
    )
    ax.grid(alpha=0.15)

    destination = out / name
    fig.savefig(destination, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", destination)

draw("V2_plate51_full_XY_quiver.png")
draw("V2_plate51_quarter_XY_quiver.png", quarter=True)

# Explicitly test the four-column direction at Y center.
iy = int(np.argmin(np.abs(y + 1352.23)))

print("\n=== FOUR-COLUMN By SIGN CHECK ===")
print(f"Plate 51, Z={z[iz]:.1f} mm, Y={y[iy]:.2f} mm")

actual = []
for target in (-3000, -1000, 1000, 3000):
    ix = int(np.argmin(np.abs(x - target)))
    value = float(B[iz, iy, ix, 1])
    src = int(P[iz, iy, ix])
    actual.append(value)

    print(
        f"X={x[ix]:+7.0f} mm  "
        f"By={value:+.5f} T  provenance={src}"
    )

expected = (+1, -1, -1, +1)
passed = all(a * s > 0 for a, s in zip(actual, expected))

print("Expected sign pattern: + - - +")
print("Observed sign check:", "PASS" if passed else "FAIL")
print("Original V3, V1 and V2 modified: NO")
