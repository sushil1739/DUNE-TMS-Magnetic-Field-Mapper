#!/usr/bin/env python3
"""Classify V3 magnetic-field support against realigned GDML steel geometry."""

from pathlib import Path
from collections import defaultdict
import importlib.util
import json

import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
REF = PROJECT / "backups/REFERENCE_CODE_AND_GEOMETRY"
DATA = (
    PROJECT
    / "backups/PRESERVED_40kA_V3_COMPLETE"
    / "gdml_global_translated_candidate_v1"
)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


g2 = load_module(
    "gdml_geometry_audit",
    REF / "gdml_geometry_audit.py"
)

with np.load(DATA / "axes_mm.npz") as a:
    x = a["x_mm"]
    y = a["y_mm"]
    z = a["z_mm"]
    plate_at_z = a["plate_at_z"]

valid = np.load(DATA / "valid.npy", mmap_mode="r")
field = np.load(DATA / "B_xyz_T.npy", mmap_mode="r")

assert valid.shape == (len(z), len(y), len(x))
assert field.shape == valid.shape + (3,)

gdml_path = REF / "realigned_geometry.gdml"
gdml = g2.GDML(gdml_path)

if gdml.issues:
    raise RuntimeError(
        f"Unsupported GDML placements: {gdml.issues}"
    )

types = {
    name: gdml.target_info(name)
    for name in g2.VOLUME_THICKNESS
}

placements = gdml.placements()
groups = defaultdict(list)

for p in placements:
    groups[round(float(p["center_mm"][2]), 4)].append(p)

layers = [groups[k] for k in sorted(groups)]

if len(layers) != 80 or any(len(layer) != 4 for layer in layers):
    raise RuntimeError(
        "Unexpected GDML geometry: expected 80 layers, four blocks each"
    )

X, Y = np.meshgrid(x, y)

steel = np.zeros(valid.shape, dtype=bool)

region = {
    str(t): {
        "steel_points": 0,
        "valid_inside_steel": 0,
        "undefined_inside_steel": 0,
        "steel_z_planes": 0,
    }
    for t in (15, 40, 80)
}

tol = 1e-3

for plate_id, blocks in enumerate(layers):

    logicals = [p["logical"] for p in blocks]

    thicknesses = [
        g2.VOLUME_THICKNESS[n]
        for n in logicals
    ]

    if len(set(thicknesses)) != 1:
        raise RuntimeError(
            f"Mixed thickness at plate {plate_id}"
        )

    thickness = thicknesses[0]
    center_z = float(blocks[0]["center_mm"][2])

    # V3 coordinates are already GDML-global.
    # Do not apply another coordinate translation.
    zi = np.flatnonzero(
        np.abs(z - center_z) < thickness / 2 - tol
    )

    if len(zi) == 0:
        raise RuntimeError(
            f"No sampled Z planes for plate {plate_id}"
        )

    if not np.all(plate_at_z[zi] == plate_id):
        raise RuntimeError(
            f"Plate-index mismatch at plate {plate_id}"
        )

    xy = np.zeros(X.shape, dtype=bool)

    for p in blocks:

        R = np.asarray(p["R"], dtype=float)

        if not np.allclose(
            R,
            np.eye(3),
            rtol=0,
            atol=1e-7
        ):
            raise RuntimeError(
                f"Unexpected block rotation at plate {plate_id}"
            )

        cx, cy, _ = p["center_mm"]
        sx, sy, _ = types[p["logical"]]["size_mm"]

        inside = (
            (np.abs(X - cx) < sx / 2 - tol)
            & (np.abs(Y - cy) < sy / 2 - tol)
        )

        if np.any(xy & inside):
            raise RuntimeError(
                f"Overlapping GDML blocks at plate {plate_id}"
            )

        xy |= inside

    steel[zi] |= xy

    sample = np.asarray(valid[zi])[:, xy]

    n = int(sample.size)
    good = int(np.count_nonzero(sample))

    r = region[str(thickness)]

    r["steel_points"] += n
    r["valid_inside_steel"] += good
    r["undefined_inside_steel"] += n - good
    r["steel_z_planes"] += len(zi)


inside = int(np.count_nonzero(steel))
inside_valid = int(np.count_nonzero(steel & valid))

outside_valid = int(
    np.count_nonzero(~steel & valid)
)

outside_missing = int(
    np.count_nonzero(~steel & ~valid)
)

result = {
    "status": "GEOMETRY CLASSIFICATION ONLY",
    "input": str(DATA),
    "gdml": str(gdml_path),
    "gdml_layers": len(layers),
    "gdml_blocks": len(placements),
    "inside_steel": {
        "total": inside,
        "valid": inside_valid,
        "undefined": inside - inside_valid,
        "coverage_percent": (
            100 * inside_valid / inside
        ),
    },
    "outside_steel": {
        "valid": outside_valid,
        "undefined": outside_missing,
    },
    "by_thickness_mm": region,
    "field_modified": False,
    "limitations": [
        "Classification samples grid nodes, not arbitrary particle positions.",
        "Cubic interpolation stencil requirements not yet classified.",
        "Undefined field recovery not yet implemented.",
    ],
}

out = (
    PROJECT
    / "validation/01_missing_field_classification.json"
)

out.parent.mkdir(parents=True, exist_ok=True)

out.write_text(
    json.dumps(result, indent=2) + "\n"
)

print("\n=== GDML STEEL COVERAGE ===")
print("Layers:", len(layers))
print("Blocks:", len(placements))

print("Inside steel:", f"{inside:,}")
print("Valid inside:", f"{inside_valid:,}")
print("Missing inside:", f"{inside-inside_valid:,}")

print(
    "Coverage:",
    f"{100 * inside_valid / inside:.4f}%"
)

print("\n=== BY STEEL THICKNESS ===")

for thickness, r in region.items():
    print(
        f"{thickness} mm: "
        f"valid={r['valid_inside_steel']:,}, "
        f"missing={r['undefined_inside_steel']:,}"
    )

print(
    "\nOutside steel, valid:",
    f"{outside_valid:,}"
)

print(
    "Outside steel, undefined:",
    f"{outside_missing:,}"
)

print("\nSaved:", out)
print("Field arrays modified: NO")
