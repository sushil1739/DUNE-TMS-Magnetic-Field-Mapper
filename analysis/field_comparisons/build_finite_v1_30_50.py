#!/usr/bin/env python3
"""Construct 30/50 kA finite V1 using December 40 kA GDML-block rules.

0 = assumed zero outside supported steel
1 = original FEM-supported value
2 = nearest supported value within same GDML plate/block

Engineering candidate only; not physics validated.
"""
import os
from pathlib import Path
from collections import defaultdict
import importlib.util
import json
import hashlib

import numpy as np
from scipy.ndimage import distance_transform_edt

ROOT = Path(os.environ.get("TMS_BFIELD_DATA_ROOT", str(Path.home() / "CODES/TMS_BFIELD_DEC2026"))).expanduser().resolve()
PROJECT = ROOT / "TMS_MAPPER_DEC09_UPDATED"
REF = PROJECT / "backups/REFERENCE_CODE_AND_GEOMETRY"
MASKS = PROJECT / "validation/02_geometry_masks.npz"
OUTPUT_ROOT = PROJECT / "output"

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

gdml = g2.GDML(REF / "realigned_geometry.gdml")
if gdml.issues:
    raise RuntimeError(gdml.issues)

types = {n: gdml.target_info(n) for n in g2.VOLUME_THICKNESS}

groups = defaultdict(list)
for p in gdml.placements():
    groups[round(float(p["center_mm"][2]), 4)].append(p)

layers = [groups[k] for k in sorted(groups)]
assert len(layers) == 80
assert all(len(blocks) == 4 for blocks in layers)

with np.load(MASKS) as f:
    steel = f["steel"].copy()
    support = f["cubic_support"].copy()

assert np.all(steel <= support)

# Check both destinations before constructing either.
for current in (30, 50):
    dst = OUTPUT_ROOT / f"{current}kA_FINITE_FIELD_CANDIDATE_V1"
    if dst.exists():
        raise FileExistsError(f"STOP: {dst} already exists")

def build(current):
    src = OUTPUT_ROOT / (
        f"{current}kA_GDML_ALIGNED_ELEMENT_V1_CANDIDATE"
    )
    dst = OUTPUT_ROOT / f"{current}kA_FINITE_FIELD_CANDIDATE_V1"

    with np.load(src / "axes_mm.npz") as f:
        axes = {k: f[k].copy() for k in f.files}

    x, y, z = (axes[k] for k in ("x_mm", "y_mm", "z_mm"))
    plate_at_z = axes["plate_at_z"]

    original = np.load(src / "B_xyz_T.npy", mmap_mode="r")
    valid = np.load(src / "valid.npy", mmap_mode="r")

    assert original.shape == valid.shape + (3,)
    assert valid.shape == steel.shape
    assert np.all(np.isfinite(original[valid]))
    assert not np.any(np.isfinite(original[~valid]).all(axis=-1))

    candidate = np.zeros(original.shape, dtype=np.float32)
    candidate[valid] = original[valid]

    provenance = np.zeros(valid.shape, dtype=np.uint8)
    provenance[valid] = 1

    reconstructed_steel = np.zeros(valid.shape, dtype=bool)
    filled = {15: 0, 40: 0, 80: 0}

    for plate_id, blocks in enumerate(layers):
        thickness = int(
            g2.VOLUME_THICKNESS[blocks[0]["logical"]]
        )

        if any(
            int(g2.VOLUME_THICKNESS[b["logical"]]) != thickness
            for b in blocks
        ):
            raise RuntimeError("Mixed thicknesses in plate")

        cz = float(blocks[0]["center_mm"][2])
        zi = np.flatnonzero(
            np.abs(z - cz) < thickness / 2 - 1e-3
        )

        if len(zi) != thickness // 5:
            raise RuntimeError(f"Incorrect Z planes: plate {plate_id}")

        if not np.all(plate_at_z[zi] == plate_id):
            raise RuntimeError(f"Plate index mismatch: {plate_id}")

        for block in blocks:
            R = np.asarray(block["R"], dtype=float)

            if not np.allclose(R, np.eye(3), atol=1e-7):
                raise RuntimeError("Unsupported GDML block rotation")

            cx, cy, _ = block["center_mm"]
            sx, sy, _ = types[block["logical"]]["size_mm"]

            xi = np.flatnonzero(np.abs(x-cx) < sx/2 - 1e-3)
            yi = np.flatnonzero(np.abs(y-cy) < sy/2 - 1e-3)

            if not len(xi) or not len(yi):
                raise RuntimeError("Empty steel block")

            index = np.ix_(zi, yi, xi)

            if np.any(reconstructed_steel[index]):
                raise RuntimeError("Overlapping GDML blocks")

            reconstructed_steel[index] = True

            local_valid = np.asarray(valid[index])
            missing = ~local_valid

            if not local_valid.any():
                raise RuntimeError(
                    f"No FEM support: plate {plate_id}, {block['logical']}"
                )

            if not missing.any():
                continue

            _, nearest = distance_transform_edt(
                missing,
                sampling=(5.0, 100.0, 100.0),
                return_indices=True
            )

            local_original = np.asarray(original[index])
            recovered = local_original[tuple(nearest)]

            if not np.all(np.isfinite(recovered[missing])):
                raise RuntimeError("Non-finite recovered field")

            updated = candidate[index].copy()
            updated[missing] = recovered[missing]
            candidate[index] = updated

            marks = provenance[index].copy()
            marks[missing] = 2
            provenance[index] = marks

            filled[thickness] += int(missing.sum())

        if (plate_id + 1) % 10 == 0:
            print(
                f"{current} kA: {plate_id+1}/80 plates",
                flush=True
            )

    if not np.array_equal(reconstructed_steel, steel):
        raise RuntimeError("GDML steel mask mismatch")

    if not np.all(np.isfinite(candidate)):
        raise RuntimeError("Non-finite V1 values")

    if not np.array_equal(candidate[valid], original[valid]):
        raise RuntimeError("Original FEM-supported vectors changed")

    if np.count_nonzero(provenance == 2) != np.count_nonzero(
        steel & ~valid
    ):
        raise RuntimeError("Recovered-node count mismatch")

    if np.any((provenance == 0) & steel):
        raise RuntimeError("Undefined steel remains")

    # Only write after all construction checks pass.
    dst.mkdir(parents=True, exist_ok=False)

    np.save(dst / "B_xyz_T.npy", candidate)
    np.save(dst / "provenance.npy", provenance)
    np.savez_compressed(dst / "axes_mm.npz", **axes)

    metadata = {
        "current_kA": current,
        "status": "FINITE V1 ENGINEERING CANDIDATE",
        "physics_validated": False,
        "edep_sim_certified": False,
        "source": str(src),
        "geometry": str(REF / "realigned_geometry.gdml"),
        "algorithm": "December 40kA finite V1 GDML-block recovery",
        "grid_spacing_mm": [100, 100, 5],
        "original_valid_vectors_preserved": True,
        "provenance_counts": {
            str(k): int(np.count_nonzero(provenance == k))
            for k in (0, 1, 2)
        },
        "recovered_steel_by_thickness": filled,
        "limitations": [
            "Original 30/50 kA element-V1 coverage differs from 40 kA recovered source",
            "Nearest-supported field is an estimate, not FEM",
            "Outside-steel zero field is assumed",
            "Legacy reflection is not independently validated",
            "No Edep-sim or muon-propagation validation"
        ]
    }

    for name in ("B_xyz_T.npy", "provenance.npy", "axes_mm.npz"):
        metadata[name + "_sha256"] = sha256(dst / name)

    (dst / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    print(f"\n{current} kA V1 CREATED: {dst}")
    print("Original FEM nodes:", int(valid.sum()))
    print("Recovered steel nodes:", filled)
    print("All field values finite: YES")

for current in (30, 50):
    build(current)

print("\n30/50 kA V1 construction complete.")
print("All source datasets preserved.")
