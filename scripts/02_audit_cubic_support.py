#!/usr/bin/env python3
"""Audit missing V3 values within a conservative cubic stencil around GDML steel."""

from pathlib import Path
from collections import defaultdict
import importlib.util
import json

import numpy as np
from scipy.ndimage import binary_dilation

PROJECT = Path(__file__).resolve().parents[1]
REF = PROJECT / "backups/REFERENCE_CODE_AND_GEOMETRY"
DATA = PROJECT / "backups/PRESERVED_40kA_V3_COMPLETE/gdml_global_translated_candidate_v1"

def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

g2 = load_module("geometry", REF / "gdml_geometry_audit.py")
gdml = g2.GDML(REF / "realigned_geometry.gdml")

if gdml.issues:
    raise RuntimeError(gdml.issues)

types = {n: gdml.target_info(n) for n in g2.VOLUME_THICKNESS}

with np.load(DATA / "axes_mm.npz") as a:
    x, y, z = (a[k] for k in ("x_mm", "y_mm", "z_mm"))
    plate_at_z = a["plate_at_z"]

valid = np.load(DATA / "valid.npy", mmap_mode="r")

groups = defaultdict(list)
for p in gdml.placements():
    groups[round(float(p["center_mm"][2]), 4)].append(p)

layers = [groups[k] for k in sorted(groups)]
assert len(layers) == 80 and all(len(ps) == 4 for ps in layers)

X, Y = np.meshgrid(x, y)
steel = np.zeros(valid.shape, dtype=bool)

for plate_id, blocks in enumerate(layers):
    thickness = g2.VOLUME_THICKNESS[blocks[0]["logical"]]
    cz = float(blocks[0]["center_mm"][2])
    zi = np.flatnonzero(np.abs(z - cz) < thickness / 2 - 1e-3)

    if not len(zi) or not np.all(plate_at_z[zi] == plate_id):
        raise RuntimeError(f"Plate mismatch: {plate_id}")

    xy = np.zeros((len(y), len(x)), dtype=bool)

    for p in blocks:
        R = np.asarray(p["R"], dtype=float)
        if not np.allclose(R, np.eye(3), atol=1e-7, rtol=0):
            raise RuntimeError("Non-identity steel rotation")
        cx, cy, _ = p["center_mm"]
        sx, sy, _ = types[p["logical"]]["size_mm"]
        xy |= ((np.abs(X - cx) < sx / 2 - 1e-3) &
               (np.abs(Y - cy) < sy / 2 - 1e-3))

    steel[zi] |= xy

# Conservative neighborhood: any cubic query around steel may reach
# two grid samples in either direction. This is an overestimate, not
# an exact count of the interpolator's nonzero weights.
structure = np.ones((5, 5, 5), dtype=bool)
support = binary_dilation(steel, structure=structure)

missing_steel = steel & ~valid
missing_support_air = support & ~steel & ~valid

report = {
    "status": "CONSERVATIVE CUBIC SUPPORT AUDIT",
    "steel_grid_points": int(steel.sum()),
    "undefined_inside_steel": int(missing_steel.sum()),
    "support_grid_points": int(support.sum()),
    "undefined_outside_steel_inside_support": int(missing_support_air.sum()),
    "total_undefined_inside_support": int((support & ~valid).sum()),
    "undefined_outside_support": int((~support & ~valid).sum()),
    "field_modified": False,
    "caveat": "Five-node dilation is conservative; actual cubic kernel uses four nodes per axis and queries continuous particle positions."
}

out = PROJECT / "validation/02_cubic_support_audit.json"
out.write_text(json.dumps(report, indent=2) + "\n")

print("\n=== CUBIC SUPPORT AUDIT ===")
for key, value in report.items():
    print(f"{key}: {value}")
print("\nSaved:", out)

# Save reusable geometry masks for the new mapper builder.
mask_file = PROJECT / "validation/02_geometry_masks.npz"

if mask_file.exists():
    raise SystemExit(f"STOP: Geometry masks already saved: {mask_file}")

np.savez_compressed(
    mask_file,
    steel=steel,
    cubic_support=support,
)

with np.load(mask_file) as saved:
    assert np.array_equal(saved["steel"], steel)
    assert np.array_equal(saved["cubic_support"], support)

print("Geometry masks saved and verified:", mask_file)
print("Original V3 field values modified: NO")
