#!/usr/bin/env python3
"""40 kA V3 steel-only representative-field profiles.

Historical analysis concepts:
  TMS_FULL_STEEL_REPRESENTATIVE_B.py
  TMS_CENTRAL_STEEL_REPRESENTATIVE_B.py
  TMS_FLAT_CENTRAL_STEEL_REPRESENTATIVE_B.py

Uses actual GDML block placement and dimensions.
Does not modify magnetic-field input arrays.
"""
from pathlib import Path
from collections import defaultdict
import csv
import importlib.util
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SOURCE = (
    Path.home() / "CODES/TMS_BFIELD_DEC2026/"
    "TMS_MAPPER_DEC09_UPDATED/output/"
    "40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
)
GDML = ROOT / "gdml/nd_hall_80layers_40kA_FINITE_V3_volTMS.gdml"
AUDIT = ROOT / "backups/REFERENCE_CODE_AND_GEOMETRY/gdml_geometry_audit.py"
OUT = ROOT / "plots/field_comparisons/40kA_V3_representative"

if OUT.exists():
    raise SystemExit(f"STOP: Existing results will not be overwritten: {OUT}")

spec = importlib.util.spec_from_file_location("geometry_audit", AUDIT)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

geometry = mod.GDML(GDML)
if geometry.issues:
    raise RuntimeError(f"GDML geometry issues: {geometry.issues}")

with np.load(SOURCE / "axes_mm.npz") as axes:
    x = axes["x_mm"].copy()
    y = axes["y_mm"].copy()
    z = axes["z_mm"].copy()
    plate_at_z = axes["plate_at_z"].copy()

B = np.load(SOURCE / "B_xyz_T.npy", mmap_mode="r")
assert B.shape == (len(z), len(y), len(x), 3)

groups = defaultdict(list)
for p in geometry.placements():
    groups[round(float(p["center_mm"][2]), 4)].append(p)

if len(groups) != 80 or any(len(v) != 4 for v in groups.values()):
    raise RuntimeError("Expected exactly 80 layers of four steel blocks")

layers = [groups[k] for k in sorted(groups)]
yy, xx = np.meshgrid(y, x, indexing="ij")
y_center = float(np.mean([p["center_mm"][1] for p in layers[0]]))

# Historical flat-central windows, in source-local longitudinal coordinates.
FLAT_WINDOWS = {
    "Thin": (-3300.0, -2300.0),
    "Thick": (-1800.0, 200.0),
    "Double-thick": (300.0, 3000.0),
}

# Original source-local z=-4000 maps to the first V3 z-grid coordinate.
# This conversion is used only to reproduce historical flat selection.
local_offset = float(z[0]) + 4000.0

records = []
for plate_id, blocks in enumerate(layers):
    center = float(blocks[0]["center_mm"][2])
    thickness = float(mod.VOLUME_THICKNESS[blocks[0]["logical"]])

    if any(float(mod.VOLUME_THICKNESS[p["logical"]]) != thickness
           for p in blocks):
        raise RuntimeError(f"Inconsistent thickness at plate {plate_id}")

    region = {15: "Thin", 40: "Thick", 80: "Double-thick"}[int(thickness)]

    steel = np.zeros(xx.shape, dtype=bool)
    for p in blocks:
        info = geometry.target_info(p["logical"])
        sx, sy, _ = info["size_mm"]
        cx, cy, _ = p["center_mm"]
        steel |= (
            (np.abs(xx - cx) < sx / 2 - 1e-5) &
            (np.abs(yy - cy) < sy / 2 - 1e-5)
        )

    central = (
        steel &
        (np.abs(xx) >= 10.0) &
        (np.abs(xx) <= 3730.0) &
        (np.abs(yy - y_center) <= 1780.0)
    )

    zi = np.flatnonzero(
        (np.abs(z - center) < thickness / 2 - 1e-5) &
        (plate_at_z == plate_id)
    )
    if len(zi) == 0 or not steel.any() or not central.any():
        raise RuntimeError(f"Empty plate selection: {plate_id}")

    full_sum = central_sum = 0.0
    full_count = central_count = 0

    for iz in zi:
        magnitude = np.linalg.norm(np.asarray(B[iz], dtype=float), axis=-1)
        if not np.isfinite(magnitude[steel]).all():
            raise RuntimeError(f"Nonfinite field in plate {plate_id}")
        full_sum += float(magnitude[steel].sum())
        central_sum += float(magnitude[central].sum())
        full_count += int(steel.sum())
        central_count += int(central.sum())

    local_center = center - local_offset
    lo, hi = FLAT_WINDOWS[region]

    records.append({
        "plate": plate_id,
        "region": region,
        "z_center_mm": center,
        "z_local_mm": local_center,
        "thickness_mm": thickness,
        "full_B_T": full_sum / full_count,
        "central_B_T": central_sum / central_count,
        "flat_selected": bool(lo < local_center < hi),
        "full_samples": full_count,
        "central_samples": central_count,
    })

if len(records) != 80:
    raise RuntimeError("Incomplete physical-plate coverage")

centers = np.array([r["z_center_mm"] for r in records])
thicknesses = np.array([r["thickness_mm"] for r in records])
full = np.array([r["full_B_T"] for r in records])
central = np.array([r["central_B_T"] for r in records])
flat = np.array([r["flat_selected"] for r in records], dtype=bool)

WINDOW_MM = 400.0

def representative(values, selected):
    """Steel-overlap-weighted 400 mm longitudinal mean."""
    lower = np.maximum(
        centers[None, :] - thicknesses[None, :] / 2,
        z[:, None] - WINDOW_MM / 2
    )
    upper = np.minimum(
        centers[None, :] + thicknesses[None, :] / 2,
        z[:, None] + WINDOW_MM / 2
    )
    overlap = np.maximum(0.0, upper - lower)
    overlap[:, ~selected] = 0.0
    denominator = overlap.sum(axis=1)
    result = np.full(len(z), np.nan)
    valid = denominator > 0
    result[valid] = (
        overlap[valid] @ values
    ) / denominator[valid]
    return result

profiles = {
    "full": representative(full, np.ones(80, dtype=bool)),
    "central": representative(central, np.ones(80, dtype=bool)),
    "flat_central": representative(central, flat),
}

OUT.mkdir(parents=True, exist_ok=False)

with (OUT / "plate_means.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(records[0]))
    w.writeheader()
    w.writerows(records)

with (OUT / "profiles_400mm.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["z_gdml_mm", "z_local_mm",
                "full_T", "central_T", "flat_central_T"])
    for i, zv in enumerate(z):
        w.writerow([
            float(zv), float(zv - local_offset),
            *(float(profiles[k][i]) for k in
              ("full", "central", "flat_central"))
        ])

styles = [
    ("full", "01_full_steel.png", "Full steel"),
    ("central", "02_central_steel.png", "Central steel"),
    ("flat_central", "03_flat_central_steel.png",
     "Flat central steel"),
]

for key, filename, label in styles:
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.plot(z - local_offset, profiles["full"],
            label="Full steel", alpha=0.5)
    if key != "full":
        ax.plot(z - local_offset, profiles[key],
                label=label, linewidth=1.8)
    ax.set(
        xlabel="Source-local longitudinal position z [mm]",
        ylabel="Representative |B| [T]",
        title=f"40 kA V3 — {label} — 400 mm steel-weighted profile"
    )
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / filename, dpi=170)
    plt.close(fig)

summary = {
    "current_kA": 40,
    "map": str(SOURCE),
    "gdml": str(GDML),
    "physical_layers": 80,
    "window_mm": WINDOW_MM,
    "method": "per-plate voxel mean |B|; steel-overlap weighted window",
    "flat_selected_plates": int(flat.sum()),
    "flat_windows_local_mm": FLAT_WINDOWS,
    "limitations": [
        "Grid-cell mean approximates a steel-volume average.",
        "100 mm transverse resolution limits edge precision.",
        "Flat windows are historical selections, not automatic tail removal.",
        "The selected V3 field includes estimated and recovered nodes.",
        "This is not an independent FEM or physics validation."
    ],
}
(OUT / "metadata.json").write_text(json.dumps(summary, indent=2) + "\n")

print("\n=== RESULTS GENERATED ===")
for p in sorted(OUT.iterdir()):
    print(p)
print("\nRegion plate counts:")
for region in ("Thin", "Thick", "Double-thick"):
    print(region, sum(r["region"] == region for r in records))
print("Flat-selected plates:", int(flat.sum()))
print("Input arrays modified: NO")
