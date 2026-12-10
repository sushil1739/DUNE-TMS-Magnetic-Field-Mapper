#!/usr/bin/env python3
"""Experimental symmetry-constrained central-gap correction of finite V2."""

from pathlib import Path
import json
import numpy as np

project = Path(__file__).resolve().parents[1]
v2 = project / "output/40kA_FINITE_FIELD_CANDIDATE_V2"
v3 = project / "output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
original = (
    project / "backups/PRESERVED_40kA_V3_COMPLETE"
    / "gdml_global_translated_candidate_v1"
)

if v3.exists():
    raise SystemExit("STOP: V3 candidate already exists; no overwrite")

with np.load(v2 / "axes_mm.npz") as a:
    axes = {key: a[key].copy() for key in a.files}

x = axes["x_mm"]
plate = axes["plate_at_z"]
ix = int(np.flatnonzero(np.isclose(x, 0.0))[0])

B2 = np.load(v2 / "B_xyz_T.npy", mmap_mode="r")
P2 = np.load(v2 / "provenance.npy", mmap_mode="r")
valid = np.load(original / "valid.npy", mmap_mode="r")
B_original = np.load(original / "B_xyz_T.npy", mmap_mode="r")

left = np.asarray(B2[:, :, ix-1], dtype=np.float64)
right = np.asarray(B2[:, :, ix+1], dtype=np.float64)

# Only original FEM-derived neighbors, within physical plate Z planes.
eligible = (
    (plate[:, None] >= 0)
    & (P2[:, :, ix] == 0)
    & (P2[:, :, ix-1] == 1)
    & (P2[:, :, ix+1] == 1)
)

# Test the measured parity: Bx odd, By/Bz even.
tol_bx = 0.05
tol_by = 0.10
tol_bz = 0.05

accepted = (
    eligible
    & (np.abs(left[:, :, 0] + right[:, :, 0]) <= tol_bx)
    & (np.abs(left[:, :, 1] - right[:, :, 1]) <= tol_by)
    & (np.abs(left[:, :, 2] - right[:, :, 2]) <= tol_bz)
)

B3 = np.array(B2, copy=True)
P3 = np.array(P2, copy=True)

center = B3[:, :, ix, :]
center[accepted, 0] = 0.0
center[accepted, 1] = (
    (left[:, :, 1] + right[:, :, 1]) / 2
)[accepted]
center[accepted, 2] = (
    (left[:, :, 2] + right[:, :, 2]) / 2
)[accepted]

marks = P3[:, :, ix]
marks[accepted] = 4

assert np.all(np.isfinite(B3))
assert np.array_equal(B3[valid], B_original[valid])
assert np.array_equal(B3[P2 != 0], B2[P2 != 0])
assert np.count_nonzero(P3 == 4) == np.count_nonzero(accepted)

v3.mkdir(parents=True, exist_ok=False)

np.save(v3 / "B_xyz_T.npy", B3)
np.save(v3 / "provenance.npy", P3)
np.savez_compressed(v3 / "axes_mm.npz", **axes)

metadata = {
    "status": "CENTRAL SYMMETRY EXPERIMENT — NOT PHYSICS VALIDATED",
    "source": str(v2),
    "method": "Bx odd, By/Bz even across X=0",
    "eligible_original_FEM_pairs": int(eligible.sum()),
    "accepted_central_gap_points": int(accepted.sum()),
    "rejected_pairs": int((eligible & ~accepted).sum()),
    "tolerances_T": {
        "Bx_odd": tol_bx,
        "By_even": tol_by,
        "Bz_even": tol_bz
    },
    "provenance_code_4": "symmetry-constrained central-gap estimate",
    "original_V3_preserved": True,
    "V2_preserved": True,
    "limitations": [
        "Center values are estimated, not FEM measurements.",
        "Unaccepted central nodes remain unchanged from V2.",
        "Inter-plate central-gap nodes are not corrected by this step.",
        "A 100 mm grid cannot resolve a 20 mm gap.",
        "No Edep-sim or physics validation performed."
    ]
}

(v3 / "metadata.json").write_text(
    json.dumps(metadata, indent=2) + "\n"
)

print("\n=== NEW CENTRAL-SYMMETRY CANDIDATE CREATED ===")
print("Directory:", v3)
print("Original FEM neighbor pairs:", f"{eligible.sum():,}")
print("Central nodes corrected:", f"{accepted.sum():,}")
print("Rejected pairs:", f"{(eligible & ~accepted).sum():,}")
print("Remaining central assumed-zero nodes:",
      f"{np.count_nonzero(P3[:, :, ix] == 0):,}")
print("Non-finite values:", int(np.count_nonzero(~np.isfinite(B3))))
print("Original V3 modified: NO")
print("V1/V2 modified: NO")
print("Physics validated: NO")
