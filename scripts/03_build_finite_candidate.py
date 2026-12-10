#!/usr/bin/env python3
"""Build an independent finite-field engineering candidate from preserved V3.

Provenance codes:
  0 = undefined in V3, assigned zero outside GDML steel (assumption)
  1 = original valid V3 vector, copied exactly
  2 = missing inside GDML steel, nearest supported vector in same block/plate

NOT physics validated. NOT edep-sim certified.
"""

from pathlib import Path
from collections import defaultdict
import importlib.util
import json
import hashlib

import numpy as np
from scipy.ndimage import distance_transform_edt

PROJECT = Path(__file__).resolve().parents[1]
BASE = PROJECT / "backups/PRESERVED_40kA_V3_COMPLETE/gdml_global_translated_candidate_v1"
REF = PROJECT / "backups/REFERENCE_CODE_AND_GEOMETRY"
MASKS = PROJECT / "validation/02_geometry_masks.npz"
OUTPUT = PROJECT / "output/40kA_FINITE_FIELD_CANDIDATE_V1"

if OUTPUT.exists():
    raise SystemExit(f"STOP: Output exists; refusing overwrite: {OUTPUT}")

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

spec = importlib.util.spec_from_file_location(
    "geometry_audit", REF / "gdml_geometry_audit.py"
)
g2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g2)

with np.load(BASE / "axes_mm.npz") as a:
    axes = {k: a[k].copy() for k in a.files}

x, y, z = (axes[k] for k in ("x_mm", "y_mm", "z_mm"))
plate_at_z = axes["plate_at_z"]

original = np.load(BASE / "B_xyz_T.npy", mmap_mode="r")
valid = np.load(BASE / "valid.npy", mmap_mode="r")

with np.load(MASKS) as m:
    steel = m["steel"].copy()
    cubic_support = m["cubic_support"].copy()

assert original.shape == valid.shape + (3,)
assert valid.shape == steel.shape == cubic_support.shape
assert np.all(np.isfinite(original[valid]))
assert not np.any(np.isfinite(original[~valid]).all(axis=-1))
assert np.all(steel <= cubic_support)

gdml = g2.GDML(REF / "realigned_geometry.gdml")
if gdml.issues:
    raise RuntimeError(f"Unsupported GDML placements: {gdml.issues}")

types = {n: gdml.target_info(n) for n in g2.VOLUME_THICKNESS}

groups = defaultdict(list)
for p in gdml.placements():
    groups[round(float(p["center_mm"][2]), 4)].append(p)

layers = [groups[k] for k in sorted(groups)]
if len(layers) != 80 or any(len(ps) != 4 for ps in layers):
    raise RuntimeError("Expected 80 plates with four blocks each")

# This is a completely new array; the V3 source is read-only.
candidate = np.zeros(original.shape, dtype=np.float32)
candidate[valid] = original[valid]

provenance = np.zeros(valid.shape, dtype=np.uint8)
provenance[valid] = 1

reconstructed_steel = np.zeros(valid.shape, dtype=bool)
filled_by_thickness = {15: 0, 40: 0, 80: 0}

for plate_id, blocks in enumerate(layers):
    thickness = int(g2.VOLUME_THICKNESS[blocks[0]["logical"]])
    if any(int(g2.VOLUME_THICKNESS[b["logical"]]) != thickness for b in blocks):
        raise RuntimeError(f"Mixed thickness at plate {plate_id}")

    center_z = float(blocks[0]["center_mm"][2])
    zi = np.flatnonzero(np.abs(z - center_z) < thickness/2 - 1e-3)

    if not len(zi) or not np.all(plate_at_z[zi] == plate_id):
        raise RuntimeError(f"Z/plate mismatch at plate {plate_id}")

    for block_id, p in enumerate(blocks):
        R = np.asarray(p["R"], dtype=float)
        if not np.allclose(R, np.eye(3), rtol=0, atol=1e-7):
            raise RuntimeError(f"Unsupported block rotation: plate {plate_id}")

        cx, cy, _ = p["center_mm"]
        sx, sy, _ = types[p["logical"]]["size_mm"]

        xi = np.flatnonzero(np.abs(x - cx) < sx/2 - 1e-3)
        yi = np.flatnonzero(np.abs(y - cy) < sy/2 - 1e-3)

        if not len(xi) or not len(yi):
            raise RuntimeError(f"Empty block grid: plate {plate_id}, block {block_id}")

        index = np.ix_(zi, yi, xi)

        if np.any(reconstructed_steel[index]):
            raise RuntimeError(f"Overlapping block grid: plate {plate_id}")

        reconstructed_steel[index] = True

        local_valid = np.asarray(valid[index])
        missing = ~local_valid

        if not np.any(local_valid):
            raise RuntimeError(
                f"No supported FEM samples: plate {plate_id}, block {block_id}"
            )

        if not np.any(missing):
            continue

        # Nearest supported sample IN THIS PLATE AND GDML BLOCK.
        # Anisotropic distances reflect the actual physical grid spacing.
        distances, nearest_indices = distance_transform_edt(
            missing,
            sampling=(5.0, 100.0, 100.0),
            return_distances=True,
            return_indices=True
        )

        local_field = np.asarray(original[index])
        recovered = local_field[tuple(nearest_indices)]

        if not np.all(np.isfinite(recovered[missing])):
            raise RuntimeError("Recovered a non-finite field value")

        updated = candidate[index].copy()
        updated[missing] = recovered[missing]
        candidate[index] = updated

        marks = provenance[index].copy()
        marks[missing] = 2
        provenance[index] = marks

        filled_by_thickness[thickness] += int(missing.sum())

    print(
        f"Plate {plate_id+1:02d}/80, {thickness:2d} mm: "
        f"recovered so far {filled_by_thickness[thickness]:,}",
        flush=True
    )

if not np.array_equal(reconstructed_steel, steel):
    raise RuntimeError("STOP: Reconstructed GDML steel mask differs from validated mask")

if not np.all(np.isfinite(candidate)):
    raise RuntimeError("STOP: Non-finite values remain")

if not np.array_equal(candidate[valid], original[valid]):
    raise RuntimeError("STOP: Original valid V3 vectors changed")

if np.count_nonzero(provenance == 2) != np.count_nonzero(steel & ~valid):
    raise RuntimeError("STOP: Missing steel recovery count mismatch")

if np.any((provenance == 0) & steel):
    raise RuntimeError("STOP: Unrecovered missing steel points")

OUTPUT.mkdir(parents=True, exist_ok=False)

np.save(OUTPUT / "B_xyz_T.npy", candidate)
np.save(OUTPUT / "provenance.npy", provenance)
np.savez_compressed(OUTPUT / "axes_mm.npz", **axes)

stats = {
    "status": "FINITE ENGINEERING CANDIDATE — NOT PHYSICS VALIDATED",
    "current_kA": 40,
    "grid_spacing_mm": [100, 100, 5],
    "shape": list(candidate.shape),
    "source": str(BASE),
    "original_valid_unchanged": True,
    "all_field_values_finite": True,
    "provenance": {
        "0_outside_steel_assumed_zero": int(np.count_nonzero(provenance == 0)),
        "1_original_V3": int(np.count_nonzero(provenance == 1)),
        "2_recovered_inside_steel": int(np.count_nonzero(provenance == 2))
    },
    "recovered_inside_steel_by_thickness": filled_by_thickness,
    "limitations": [
        "Outside-steel zero field is a provisional assumption.",
        "Original valid V3 points outside steel remain unchanged.",
        "Nearest-supported recovery is discontinuous and not FEM validated.",
        "Cubic interpolation can overshoot near material boundaries.",
        "No Geant4 muon propagation or physics validation performed."
    ]
}

for filename in ("B_xyz_T.npy", "provenance.npy", "axes_mm.npz"):
    stats[filename + "_sha256"] = sha256(OUTPUT / filename)

(OUTPUT / "metadata.json").write_text(json.dumps(stats, indent=2) + "\n")

# Reload independently to verify the written arrays.
saved = np.load(OUTPUT / "B_xyz_T.npy", mmap_mode="r")
saved_marks = np.load(OUTPUT / "provenance.npy", mmap_mode="r")

assert np.all(np.isfinite(saved))
assert np.array_equal(saved[valid], original[valid])
assert np.count_nonzero(saved_marks == 2) == 133244

print("\n=== NEW MAPPER CREATED ===")
print("Directory:", OUTPUT)
print("Original V3 vectors preserved:", stats["provenance"]["1_original_V3"])
print("Recovered steel points:", stats["provenance"]["2_recovered_inside_steel"])
print("Assumed-zero points:", stats["provenance"]["0_outside_steel_assumed_zero"])
print("Non-finite values:", np.count_nonzero(~np.isfinite(saved)))
print("Original V3 modified: NO")
print("Edep-sim certified: NO")
