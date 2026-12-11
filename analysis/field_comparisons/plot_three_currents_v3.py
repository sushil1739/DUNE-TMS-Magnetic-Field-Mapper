#!/usr/bin/env python3
"""Compare 30/40/50 kA finite-V3 candidate fields in GDML steel.

Plate value: arithmetic mean of |B| over grid nodes inside GDML steel.
Regional value: steel-thickness-weighted mean of the plate values.
Not FE-volume quadrature or independent physics validation.
"""
import os
from pathlib import Path
import csv
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
PROJECT = Path(os.environ.get("TMS_BFIELD_DATA_ROOT", str(Path.home() / "CODES/TMS_BFIELD_DEC2026"))).expanduser().resolve() / "TMS_MAPPER_DEC09_UPDATED"
OUT = ROOT / "plots/field_comparisons/30_40_50kA_V3"

if OUT.exists():
    raise SystemExit(f"STOP: output already exists: {OUT}")

with np.load(PROJECT / "validation/02_geometry_masks.npz") as f:
    steel = f["steel"].copy()

thicknesses = np.array([15]*34 + [40]*22 + [80]*24)
results = {}
records = []
reference_axes = None

for current in (30, 40, 50):
    folder = PROJECT / "output" / (
        f"{current}kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
    )

    with np.load(folder / "axes_mm.npz") as f:
        axes = {key: f[key].copy() for key in (
            "x_mm", "y_mm", "z_mm", "plate_at_z"
        )}

    if reference_axes is None:
        reference_axes = axes
    else:
        for key in axes:
            if not np.array_equal(axes[key], reference_axes[key]):
                raise RuntimeError(
                    f"{current} kA: inconsistent grid axis {key}"
                )

    B = np.load(folder / "B_xyz_T.npy", mmap_mode="r")
    P = np.load(folder / "provenance.npy", mmap_mode="r")
    assert B.shape == steel.shape + (3,)
    assert P.shape == steel.shape
    assert np.all(np.isfinite(B))

    plate_mean = np.zeros(80)
    counts = np.zeros(80, dtype=int)
    z_centers = np.zeros(80)

    for pid in range(80):
        zi = np.flatnonzero(axes["plate_at_z"] == pid)
        if len(zi) != thicknesses[pid] // 5:
            raise RuntimeError(f"Bad Z-plane count: plate {pid}")

        magnitude_sum = 0.0
        count = 0

        for iz in zi:
            mask = steel[iz]
            values = np.asarray(B[iz])[mask]
            if not len(values):
                raise RuntimeError(f"Empty steel plate {pid}")

            magnitude_sum += np.linalg.norm(
                values.astype(np.float64), axis=1
            ).sum()
            count += len(values)

        plate_mean[pid] = magnitude_sum / count
        counts[pid] = count
        z_centers[pid] = axes["z_mm"][zi].mean()

    if not np.all(counts > 0):
        raise RuntimeError("Missing steel-grid support")

    results[current] = (z_centers, plate_mean)

    row = {"current_kA": current}
    for name, start, stop in (
        ("R1_15mm", 0, 34),
        ("R2_40mm", 34, 56),
        ("R3_80mm", 56, 80)
    ):
        row[name + "_T"] = float(np.average(
            plate_mean[start:stop],
            weights=thicknesses[start:stop]
        ))

    row["overall_T"] = float(np.average(
        plate_mean, weights=thicknesses
    ))
    records.append(row)

# Same continuous longitudinal axis for all three currents.
origin = min(r[0][0] for r in results.values())
fig, ax = plt.subplots(figsize=(13, 6.5))

centers = results[40][0] - origin
boundaries = [
    (centers[33] + centers[34]) / 2,
    (centers[55] + centers[56]) / 2
]

regions = [
    (0, boundaries[0], "R1 — 15 mm steel", "#dceaf9"),
    (boundaries[0], boundaries[1], "R2 — 40 mm steel", "#e5f1df"),
    (boundaries[1], centers[-1] + 80,
     "R3 — 80 mm steel", "#f8e8d8")
]

for left, right, name, color in regions:
    ax.axvspan(left, right, color=color, alpha=0.5)
    ax.text(
        (left + right) / 2, 0.97, name,
        ha="center", va="top",
        transform=ax.get_xaxis_transform(),
        fontsize=10, weight="bold"
    )

for current, color in (
    (30, "tab:blue"),
    (40, "tab:green"),
    (50, "tab:red")
):
    z, values = results[current]
    ax.plot(
        z - origin, values, marker="o", markersize=2.3,
        linewidth=1.7, color=color,
        label=f"{current} kA"
    )

ax.set(
    xlabel="Longitudinal distance from first plate center [mm]",
    ylabel="Plate-mean magnetic-field magnitude |B| [T]",
    title="DUNE TMS | 30, 40, 50 kA | Finite V3 candidate comparison",
    xlim=(0, centers[-1] + 80)
)
ax.legend(loc="lower right")
ax.grid(alpha=0.22)
fig.text(
    0.5, 0.015,
    "GDML steel-grid averages; source coverage differs by current. "
    "Engineering candidates — not physics validated.",
    ha="center", fontsize=8
)
fig.tight_layout(rect=(0, 0.035, 1, 1))

# Create outputs only after all numerical checks pass.
OUT.mkdir(parents=True, exist_ok=False)
fig.savefig(OUT / "01_three_current_plate_means.png", dpi=200)
plt.close(fig)

with (OUT / "regional_values.csv").open(
    "w", newline=""
) as f:
    writer = csv.DictWriter(f, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)

with (OUT / "per_plate_values.csv").open(
    "w", newline=""
) as f:
    writer = csv.writer(f)
    writer.writerow([
        "plate_index", "thickness_mm", "Z_mm",
        "B_30kA_T", "B_40kA_T", "B_50kA_T"
    ])
    for i in range(80):
        writer.writerow([
            i, thicknesses[i], results[40][0][i],
            *[results[c][1][i] for c in (30, 40, 50)]
        ])

print("\n=== GDML STEEL-MASKED REPRESENTATIVE FIELD ===")
for row in records:
    print(json.dumps(row, indent=2))
print("\nSaved:", OUT)
print("All mapper arrays unchanged.")
