#!/usr/bin/env python3
"""Place existing 30/50 kA element-V1 maps on the December GDML grid.

Preserves field vectors and NaN support. No interpolation or finite-field
corrections. Engineering candidates, not Edep-sim certified.
"""
import os
from pathlib import Path
import importlib.util
import json
import numpy as np

ROOT = Path(os.environ.get("TMS_BFIELD_DATA_ROOT", str(Path.home() / "CODES/TMS_BFIELD_DEC2026"))).expanduser().resolve()
PROJECT = ROOT / "TMS_MAPPER_DEC09_UPDATED"
TARGET = PROJECT / "output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
GDML = PROJECT / "backups/REFERENCE_CODE_AND_GEOMETRY/realigned_geometry.gdml"
GEOM_CODE = PROJECT / "backups/REFERENCE_CODE_AND_GEOMETRY/gdml_geometry_audit.py"

SHIFTS = {15: 15202.5, 40: 15207.5, 80: 15217.5}
Y_SHIFT = -1352.23

spec = importlib.util.spec_from_file_location("gdml_audit", GEOM_CODE)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

geometry = module.GDML(GDML)
if geometry.issues:
    raise RuntimeError(f"GDML issues: {geometry.issues}")

groups = {}
for block in geometry.placements():
    cz = round(float(block["center_mm"][2]), 4)
    groups.setdefault(cz, []).append(block)

centers = sorted(groups)
assert len(centers) == 80
assert all(len(groups[c]) == 4 for c in centers)

with np.load(TARGET / "axes_mm.npz") as a:
    target_axes = {k: a[k].copy() for k in a.files}

x2, y2, z2 = (
    target_axes[k] for k in ("x_mm", "y_mm", "z_mm")
)
target_plate = target_axes["plate_at_z"]

plans = []

# Finish every preflight check before creating output directories.
for current in (30, 50):
    base = ROOT / (
        f"output/{current}kA/element_100mm_v1/"
        "mapper_100x100x5mm_v1"
    )
    src = base / "full_gdml_candidate"
    dst = PROJECT / "output" / (
        f"{current}kA_GDML_ALIGNED_ELEMENT_V1_CANDIDATE"
    )

    if dst.exists():
        raise FileExistsError(f"Refusing overwrite: {dst}")

    meta = json.loads((base / "metadata.json").read_text())
    assert meta["current_kA"] == current
    assert len(meta["plates"]) == 80

    with np.load(src / "axes_mm.npz") as a:
        source_axes = {k: a[k].copy() for k in a.files}

    xs, ys, zs = (
        source_axes[k] for k in ("x_mm", "y_mm", "z_mm")
    )
    source_plate = source_axes["plate_at_z"]

    assert np.allclose(xs, x2, atol=1e-6)
    assert np.allclose(ys + Y_SHIFT, y2, atol=1e-6)

    B = np.load(src / "B_xyz_T.npy", mmap_mode="r")
    valid = np.load(src / "valid.npy", mmap_mode="r")
    assert B.shape == valid.shape + (3,)
    assert valid.shape == (len(zs), len(ys), len(xs))

    assignments = []
    occupied = set()

    for p in sorted(meta["plates"], key=lambda v: v["index"]):
        pid = int(p["index"])
        thick = int(p["thickness_mm"])
        assert thick in SHIFTS
        center = float(p["center_mm"]) + SHIFTS[thick]

        if abs(center - centers[pid]) > 0.01:
            raise RuntimeError(
                f"{current} kA plate {pid}: GDML center mismatch "
                f"{center} vs {centers[pid]}"
            )

        si = np.flatnonzero(source_plate == pid)
        assert len(si) == thick // 5

        for source_idx in si:
            global_z = zs[source_idx] + SHIFTS[thick]
            target_idx = int(round((global_z - z2[0]) / 5.0))

            if not 0 <= target_idx < len(z2):
                raise RuntimeError("Target Z outside grid")

            if abs(z2[target_idx] - global_z) > 0.01:
                raise RuntimeError("Non-aligned Z grid coordinate")

            if target_plate[target_idx] != pid:
                raise RuntimeError(
                    f"{current} kA plate ID mismatch at Z={global_z}"
                )

            if target_idx in occupied:
                raise RuntimeError("Overlapping target Z planes")

            occupied.add(target_idx)
            assignments.append((int(source_idx), target_idx))

    expected = int(np.count_nonzero(target_plate >= 0))
    if len(assignments) != expected:
        raise RuntimeError(
            f"Target steel planes: expected {expected}, "
            f"mapped {len(assignments)}"
        )

    plans.append((current, src, dst, B, valid, assignments))
    print(f"{current} kA PRECHECK PASS: {len(assignments)} steel planes")

for current, src, dst, B, valid, assignments in plans:
    dst.mkdir(parents=True, exist_ok=False)

    shape = (len(z2), len(y2), len(x2))
    output_B = np.lib.format.open_memmap(
        dst / "B_xyz_T.npy", mode="w+",
        dtype=np.float32, shape=shape + (3,)
    )
    output_valid = np.lib.format.open_memmap(
        dst / "valid.npy", mode="w+",
        dtype=np.bool_, shape=shape
    )
    output_B[:] = np.nan
    output_valid[:] = False

    for si, ti in assignments:
        output_B[ti] = B[si]
        output_valid[ti] = valid[si]

    output_B.flush()
    output_valid.flush()

    np.savez(dst / "axes_mm.npz", **target_axes)

    count = int(np.count_nonzero(output_valid))
    metadata = {
        "current_kA": current,
        "status": "GDML-aligned element-V1 engineering candidate",
        "source": str(src),
        "reference_geometry": str(GDML),
        "reference_grid": str(TARGET / "axes_mm.npz"),
        "spacing_mm": [100, 100, 5],
        "x_translation_mm": 0,
        "y_translation_mm": Y_SHIFT,
        "z_translation_by_thickness_mm": SHIFTS,
        "steel_planes_mapped": len(assignments),
        "valid_grid_nodes": count,
        "field_vectors": "Copied unchanged, no interpolation",
        "reflection": "Inherited legacy candidate from source",
        "undefined_field": "NaN",
        "finite_field_corrections_applied": False,
        "edep_sim_ready": False,
        "limitations": [
            "Legacy reflection not independently physics validated",
            "No FEM recovery beyond original element V1",
            "Air gaps and unsupported nodes remain NaN",
            "No simulation reader or transport validation"
        ]
    }
    (dst / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    del output_B, output_valid

    print(f"\nCREATED {current} kA:", dst)
    print("Valid grid nodes:", count)
    print("GDML steel planes:", len(assignments))

print("\nOriginal mapper datasets unchanged.")
print("New outputs are NOT yet finite-field V3 maps.")
