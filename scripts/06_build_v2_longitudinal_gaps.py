#!/usr/bin/env python3
"""V2 experiment: fill inter-plate longitudinal gaps at common steel XY positions.

V1 and original V3 are never modified.
Provenance 3 = estimated longitudinal air-gap field.
Not physics validated.
"""

from pathlib import Path
import json
import hashlib
import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
V1 = PROJECT / "output/40kA_FINITE_FIELD_CANDIDATE_V1"
V2 = PROJECT / "output/40kA_FINITE_FIELD_CANDIDATE_V2"
MASKS = PROJECT / "validation/02_geometry_masks.npz"
ORIGINAL = (
    PROJECT / "backups/PRESERVED_40kA_V3_COMPLETE"
    / "gdml_global_translated_candidate_v1"
)

if V2.exists():
    raise SystemExit(f"STOP: V2 already exists: {V2}")

with np.load(V1 / "axes_mm.npz") as data:
    axes = {k: data[k].copy() for k in data.files}

z = axes["z_mm"]
plates = axes["plate_at_z"]

B1 = np.load(V1 / "B_xyz_T.npy", mmap_mode="r")
P1 = np.load(V1 / "provenance.npy", mmap_mode="r")
original_valid = np.load(ORIGINAL / "valid.npy", mmap_mode="r")
original_B = np.load(ORIGINAL / "B_xyz_T.npy", mmap_mode="r")

with np.load(MASKS) as data:
    steel = data["steel"]
    support = data["cubic_support"]

B2 = np.array(B1, copy=True)
P2 = np.array(P1, copy=True)

if not np.all(np.isfinite(B1)):
    raise RuntimeError("V1 is not finite")

if not np.array_equal(B2[original_valid], original_B[original_valid]):
    raise RuntimeError("Original V3 fields differ")

records = []
total_filled = 0

for plate in range(79):
    previous = np.flatnonzero(plates == plate)
    following = np.flatnonzero(plates == plate + 1)

    if not len(previous) or not len(following):
        raise RuntimeError(f"Missing Z planes for plate {plate}")

    left = int(previous[-1])
    right = int(following[0])

    gap_indices = np.arange(left + 1, right)

    if not len(gap_indices):
        raise RuntimeError(f"No sampled gap between plates {plate+1} and {plate+2}")

    if not np.all(plates[gap_indices] == -1):
        raise RuntimeError(f"Unexpected plate indices in gap {plate+1}")

    # Only interpolate where both facing plate surfaces are steel.
    # This avoids connecting a field across unrelated transverse blocks.
    common_xy = steel[left] & steel[right]

    if not np.any(common_xy):
        raise RuntimeError(f"No common transverse steel at gap {plate+1}")

    left_field = np.asarray(B1[left], dtype=np.float64)
    right_field = np.asarray(B1[right], dtype=np.float64)

    filled = 0

    for k in gap_indices:
        fraction = (z[k] - z[left]) / (z[right] - z[left])

        if not (0 < fraction < 1):
            raise RuntimeError("Bad interpolation fraction")

        # Fill only undefined V1 values.
        fill = common_xy & (P2[k] == 0)

        estimate = (
            (1.0 - fraction) * left_field
            + fraction * right_field
        )

        B2[k][fill] = estimate[fill].astype(np.float32)
        P2[k][fill] = 3

        filled += int(np.count_nonzero(fill))

    total_filled += filled

    records.append({
        "between_plates": [plate + 1, plate + 2],
        "gap_sample_planes": len(gap_indices),
        "filled_grid_points": filled,
        "facing_steel_separation_mm": float(z[right] - z[left])
    })

if not np.all(np.isfinite(B2)):
    raise RuntimeError("Nonfinite values in V2")

if not np.array_equal(B2[original_valid], original_B[original_valid]):
    raise RuntimeError("Original V3 values changed")

if np.any(P2[steel] == 3):
    raise RuntimeError("Gap interpolation accidentally modified steel")

# Whole-gap interpolation intentionally extends beyond the conservative
# cubic-support mask. Record its extent instead of rejecting those points.
outside_support = int(np.count_nonzero((P2 == 3) & ~support))
print("Interpolated gap points outside cubic support:", outside_support)

if int(np.count_nonzero(P2 == 3)) != total_filled:
    raise RuntimeError("Provenance count mismatch")

if not np.array_equal(B2[P1 != 0], B1[P1 != 0]):
    raise RuntimeError("Previously supported V1 points changed")

V2.mkdir(parents=True, exist_ok=False)

np.save(V2 / "B_xyz_T.npy", B2)
np.save(V2 / "provenance.npy", P2)
np.savez_compressed(V2 / "axes_mm.npz", **axes)

metadata = {
    "status": "V2 ENGINEERING EXPERIMENT — NOT PHYSICS VALIDATED",
    "source": str(V1),
    "original_V3_preserved": True,
    "V1_existing_nonzero_provenance_preserved": True,
    "longitudinal_gap_values_added": total_filled,
    "method": "Linear interpolation between facing steel-grid values at common XY positions",
    "provenance_codes": {
        "0": "V1 assumed zero, unchanged",
        "1": "original V3",
        "2": "V1 recovered steel",
        "3": "V2 estimated inter-plate gap"
    },
    "limitations": [
        "Longitudinal gap interpolation is not a FEM fringe-field solution.",
        "Transverse boundaries retain V1 assumptions.",
        "Cubic interpolation may overshoot.",
        "No Edep-sim or muon physics validation yet."
    ],
    "gaps": records
}

(V2 / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

saved = np.load(V2 / "B_xyz_T.npy", mmap_mode="r")
assert np.all(np.isfinite(saved))
assert np.array_equal(saved[original_valid], original_B[original_valid])

print("\n=== V2 CREATED ===")
print("Directory:", V2)
print("Inter-plate gaps processed:", len(records))
print("Previously undefined points filled:", f"{total_filled:,}")
print("Nonfinite values:", int(np.count_nonzero(~np.isfinite(saved))))
print("Original V3 modified: NO")
print("V1 modified: NO")
print("Physics validated: NO")
