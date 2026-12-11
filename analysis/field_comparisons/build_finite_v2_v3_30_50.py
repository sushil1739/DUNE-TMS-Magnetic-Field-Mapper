#!/usr/bin/env python3
"""Reproduce December 40 kA finite V2/V3 rules for 30 and 50 kA.

V2: longitudinal interpolation at common facing steel XY locations.
V3: conditional Bx-odd, By/Bz-even symmetry at X=0.
Original FEM-supported vectors and all earlier stages are preserved.
Engineering experiments, NOT physics validated.
"""
import os
from pathlib import Path
import hashlib
import json

import numpy as np

ROOT = Path(os.environ.get("TMS_BFIELD_DATA_ROOT", str(Path.home() / "CODES/TMS_BFIELD_DEC2026"))).expanduser().resolve()
PROJECT = ROOT / "TMS_MAPPER_DEC09_UPDATED"
OUT = PROJECT / "output"
MASKS = PROJECT / "validation/02_geometry_masks.npz"

with np.load(MASKS) as f:
    steel = f["steel"].copy()
    support = f["cubic_support"].copy()

assert steel.shape == support.shape
assert np.all(steel <= support)

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def save_stage(path, B, P, axes, metadata):
    if path.exists():
        raise FileExistsError(f"Refusing overwrite: {path}")

    path.mkdir(parents=True, exist_ok=False)
    np.save(path / "B_xyz_T.npy", B)
    np.save(path / "provenance.npy", P)
    np.savez_compressed(path / "axes_mm.npz", **axes)

    metadata["provenance_counts"] = {
        str(k): int(np.count_nonzero(P == k))
        for k in range(5)
    }
    metadata["all_finite"] = bool(np.all(np.isfinite(B)))
    metadata["physics_validated"] = False
    metadata["edep_sim_certified"] = False

    for name in ("B_xyz_T.npy", "provenance.npy", "axes_mm.npz"):
        metadata[name + "_sha256"] = sha256(path / name)

    (path / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

def build(current):
    original_dir = OUT / (
        f"{current}kA_GDML_ALIGNED_ELEMENT_V1_CANDIDATE"
    )
    v1 = OUT / f"{current}kA_FINITE_FIELD_CANDIDATE_V1"
    v2 = OUT / f"{current}kA_FINITE_FIELD_CANDIDATE_V2"
    v3 = OUT / (
        f"{current}kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
    )

    with np.load(v1 / "axes_mm.npz") as f:
        axes = {k: f[k].copy() for k in f.files}

    z = axes["z_mm"]
    plates = axes["plate_at_z"]
    x = axes["x_mm"]

    B1 = np.load(v1 / "B_xyz_T.npy", mmap_mode="r")
    P1 = np.load(v1 / "provenance.npy", mmap_mode="r")
    original = np.load(
        original_dir / "B_xyz_T.npy", mmap_mode="r"
    )
    valid = np.load(
        original_dir / "valid.npy", mmap_mode="r"
    )

    if B1.shape != steel.shape + (3,):
        raise RuntimeError("Grid and geometry mask mismatch")

    if not np.all(np.isfinite(B1)):
        raise RuntimeError("V1 contains non-finite values")

    if not np.array_equal(B1[valid], original[valid]):
        raise RuntimeError("Original FEM field altered in V1")

    if not np.all(P1[valid] == 1):
        raise RuntimeError("Incorrect original provenance")

    if np.any(P1[steel] == 0):
        raise RuntimeError("V1 has unrecovered steel nodes")

    # V2: retain all V1 values and interpolate only unset gap nodes.
    B2 = np.array(B1, copy=True)
    P2 = np.array(P1, copy=True)
    records = []
    total = 0

    for plate in range(79):
        before = np.flatnonzero(plates == plate)
        after = np.flatnonzero(plates == plate + 1)

        if not len(before) or not len(after):
            raise RuntimeError(f"Missing plate {plate}")

        left = int(before[-1])
        right = int(after[0])
        gap = np.arange(left + 1, right)

        if not len(gap) or not np.all(plates[gap] == -1):
            raise RuntimeError(f"Invalid gap after plate {plate}")

        common = steel[left] & steel[right]

        if not np.any(common):
            raise RuntimeError("No common facing steel XY positions")

        left_field = np.asarray(B1[left], dtype=np.float64)
        right_field = np.asarray(B1[right], dtype=np.float64)

        filled = 0

        for k in gap:
            fraction = (z[k] - z[left]) / (z[right] - z[left])

            if not 0 < fraction < 1:
                raise RuntimeError("Invalid interpolation fraction")

            mask = common & (P2[k] == 0)

            estimate = (
                (1 - fraction) * left_field
                + fraction * right_field
            )

            B2[k][mask] = estimate[mask].astype(np.float32)
            P2[k][mask] = 3
            filled += int(mask.sum())

        total += filled
        records.append({
            "between_plate_indices": [plate, plate + 1],
            "gap_planes": int(len(gap)),
            "filled_nodes": filled
        })

    if not np.array_equal(B2[valid], original[valid]):
        raise RuntimeError("FEM values changed during V2")

    if not np.array_equal(B2[P1 != 0], B1[P1 != 0]):
        raise RuntimeError("Existing V1 values changed")

    if np.any(P2[steel] == 3):
        raise RuntimeError("V2 incorrectly changed steel")

    if int(np.count_nonzero(P2 == 3)) != total:
        raise RuntimeError("V2 provenance mismatch")

    if not np.all(np.isfinite(B2)):
        raise RuntimeError("V2 contains non-finite values")

    save_stage(v2, B2, P2, axes, {
        "current_kA": current,
        "status": "V2 LONGITUDINAL GAP EXPERIMENT",
        "source": str(v1),
        "method": "Linear field-vector interpolation between facing steel positions",
        "filled_gap_nodes": total,
        "outside_cubic_support": int(
            np.count_nonzero((P2 == 3) & ~support)
        ),
        "gap_records": records,
        "limitations": [
            "Estimated gap fields are not FEM fringe-field solutions",
            "Outside-steel zero remains an assumption elsewhere",
            "Cubic interpolation may overshoot",
            "No physics validation"
        ]
    })
    print(f"{current} kA V2 CREATED: {total:,} gap nodes")

    # V3: only correct previously unset central-X points.
    ix_values = np.flatnonzero(np.isclose(x, 0.0))
    if len(ix_values) != 1:
        raise RuntimeError("Expected one X=0 grid column")

    ix = int(ix_values[0])
    left = np.asarray(B2[:, :, ix-1], dtype=np.float64)
    right = np.asarray(B2[:, :, ix+1], dtype=np.float64)

    eligible = (
        (plates[:, None] >= 0)
        & (P2[:, :, ix] == 0)
        & (P2[:, :, ix-1] == 1)
        & (P2[:, :, ix+1] == 1)
    )

    accepted = (
        eligible
        & (np.abs(left[:, :, 0] + right[:, :, 0]) <= 0.05)
        & (np.abs(left[:, :, 1] - right[:, :, 1]) <= 0.10)
        & (np.abs(left[:, :, 2] - right[:, :, 2]) <= 0.05)
    )

    # Reuse the working V2 copy, but never modify saved V2 files.
    B3 = B2
    P3 = P2
    center = B3[:, :, ix, :]

    center[accepted, 0] = 0.0
    center[accepted, 1] = (
        (left[:, :, 1] + right[:, :, 1]) / 2
    )[accepted]
    center[accepted, 2] = (
        (left[:, :, 2] + right[:, :, 2]) / 2
    )[accepted]

    P3[:, :, ix][accepted] = 4

    saved_B2 = np.load(v2 / "B_xyz_T.npy", mmap_mode="r")
    saved_P2 = np.load(v2 / "provenance.npy", mmap_mode="r")

    if not np.all(np.isfinite(B3)):
        raise RuntimeError("V3 contains non-finite values")

    if not np.array_equal(B3[valid], original[valid]):
        raise RuntimeError("FEM values changed during V3")

    if not np.array_equal(
        B3[saved_P2 != 0], saved_B2[saved_P2 != 0]
    ):
        raise RuntimeError("Existing V2 values changed")

    if int(np.count_nonzero(P3 == 4)) != int(accepted.sum()):
        raise RuntimeError("V3 provenance mismatch")

    save_stage(v3, B3, P3, axes, {
        "current_kA": current,
        "status": "V3 CENTRAL SYMMETRY EXPERIMENT",
        "source": str(v2),
        "method": "Bx odd, By/Bz even across X=0",
        "eligible_pairs": int(eligible.sum()),
        "accepted_nodes": int(accepted.sum()),
        "rejected_pairs": int((eligible & ~accepted).sum()),
        "tolerances_T": {
            "Bx_odd": 0.05,
            "By_even": 0.10,
            "Bz_even": 0.05
        },
        "limitations": [
            "Central values are estimated rather than FEM measurements",
            "100 mm grid cannot resolve 20 mm central steel gap",
            "Legacy field reflection is unvalidated",
            "No Edep-sim or physics validation"
        ]
    })

    print(
        f"{current} kA V3 CREATED: "
        f"{int(accepted.sum()):,} symmetry-corrected nodes"
    )
    print("FEM-supported vectors preserved: YES")

# Check both destination pairs before creating any new stage.
for current in (30, 50):
    for stage in (
        f"{current}kA_FINITE_FIELD_CANDIDATE_V2",
        f"{current}kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
    ):
        if (OUT / stage).exists():
            raise FileExistsError(f"STOP: output exists: {stage}")

for current in (30, 50):
    build(current)

print("\nBoth currents: V2 and V3 construction completed.")
print("Existing source and V1 mapper files preserved.")
