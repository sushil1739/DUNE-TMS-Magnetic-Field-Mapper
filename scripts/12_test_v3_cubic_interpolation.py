#!/usr/bin/env python3
"""Numerical spot-check of the Edep-sim cubic kernel on the new 40kA map.

This reproduces the reference cubic kernel and finite-grid boundary handling.
It is NOT a compiled Geant4 / Edep-sim validation.
"""

from pathlib import Path
import json
import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
BASE = PROJECT / "output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
OUT = PROJECT / "validation/12_v3_cubic_interpolation_test.json"

with np.load(BASE / "axes_mm.npz") as a:
    x = a["x_mm"]
    y = a["y_mm"]
    z = a["z_mm"]

B = np.load(BASE / "B_xyz_T.npy", mmap_mode="r")
provenance = np.load(BASE / "provenance.npy", mmap_mode="r")

assert B.shape == (len(z), len(y), len(x), 3)
assert np.all(np.isfinite(B))

def kernel(s):
    a = np.abs(s)
    result = np.zeros_like(a, dtype=np.float64)

    m1 = a < 1
    m2 = (a > 1) & (a < 2)

    result[m1] = 1 + 0.5 * a[m1]**2 * (3*a[m1] - 5)
    result[m2] = 2 - a[m2] * (
        4 + 0.5*a[m2]*(a[m2] - 5)
    )
    return result

def cubic(points):
    """Vectorized exact-kernel interpolation, array stored [z,y,x,component]."""
    xp = (points[:, 0] - x[0]) / (x[1] - x[0])
    yp = (points[:, 1] - y[0]) / (y[1] - y[0])
    zp = (points[:, 2] - z[0]) / (z[1] - z[0])

    ix = np.floor(xp).astype(int)
    iy = np.floor(yp).astype(int)
    iz = np.floor(zp).astype(int)

    result = np.zeros((len(points), 3), dtype=np.float64)

    for dx in (-1, 0, 1, 2):
        i = ix + dx
        wx = kernel(xp - i)

        for dy in (-1, 0, 1, 2):
            j = iy + dy
            wy = kernel(yp - j)

            for dz in (-1, 0, 1, 2):
                k = iz + dz
                wz = kernel(zp - k)

                inside = (
                    (i >= 0) & (i < len(x)) &
                    (j >= 0) & (j < len(y)) &
                    (k >= 0) & (k < len(z))
                )

                if not np.any(inside):
                    continue

                ids = np.flatnonzero(inside)
                weights = (wx * wy * wz)[ids]

                result[ids] += (
                    np.asarray(B[k[ids], j[ids], i[ids]], dtype=np.float64)
                    * weights[:, None]
                )

    return result

rng = np.random.default_rng(20261209)

def sample_category(code, count=1000):
    positions = np.argwhere(provenance == code)
    if len(positions) == 0:
        return np.empty((0, 3)), np.empty((0, 3))

    chosen = positions[
        rng.choice(len(positions), size=min(count, len(positions)), replace=False)
    ]

    iz, iy, ix = chosen.T

    points = np.column_stack((x[ix], y[iy], z[iz]))
    originals = np.asarray(B[iz, iy, ix], dtype=np.float64)

    return points, originals

reports = {}

for code, label in (
    (1, "original_V3_nodes"),
    (2, "recovered_steel_nodes"),
    (3, "longitudinal_gap_nodes"),
    (4, "central_gap_nodes"),
    (0, "assumed_zero_nodes")
):
    points, originals = sample_category(code)
    evaluated = cubic(points)

    magnitudes = np.linalg.norm(evaluated, axis=1)

    reports[label] = {
        "samples": len(points),
        "nonfinite": int(np.count_nonzero(~np.isfinite(evaluated))),
        "max_B_T": float(magnitudes.max()) if len(points) else None,
        "mean_B_T": float(magnitudes.mean()) if len(points) else None,
        "max_node_reproduction_error_T": float(
            np.linalg.norm(evaluated - originals, axis=1).max()
        ) if len(points) else None,
    }

# Half-grid offsets around original and recovered steel points.
for code, label in (
    (1, "between_nodes_near_original_steel"),
    (2, "between_nodes_near_recovered_steel"),
    (3, "between_nodes_near_longitudinal_gaps"),
    (4, "between_nodes_near_central_gap")
):
    points, _ = sample_category(code, count=1500)

    points[:, 0] += 50.0
    points[:, 1] += 50.0
    points[:, 2] += 2.5

    evaluated = cubic(points)
    magnitudes = np.linalg.norm(evaluated, axis=1)

    reports[label] = {
        "samples": len(points),
        "nonfinite": int(np.count_nonzero(~np.isfinite(evaluated))),
        "min_B_T": float(magnitudes.min()),
        "median_B_T": float(np.median(magnitudes)),
        "max_B_T": float(magnitudes.max()),
        "above_3T": int(np.count_nonzero(magnitudes > 3.0)),
    }

if any(r["nonfinite"] for r in reports.values()):
    raise RuntimeError("FAIL: Non-finite cubic interpolation result")

OUT.write_text(json.dumps({
    "status": "CUBIC NUMERICAL SPOT CHECK; NOT PHYSICS CERTIFIED",
    "map": str(BASE),
    "results": reports,
    "limitations": [
        "Samples are not a full continuous-volume scan.",
        "Assumed-zero regions are not physically validated.",
        "Compiled Edep-sim behavior still needs testing."
    ]
}, indent=2) + "\n")

print("\n=== EDEP-SIM CUBIC INTERPOLATION TEST ===")
for name, report in reports.items():
    print(f"\n{name}")
    for key, value in report.items():
        print(f"  {key}: {value}")

print("\nSaved:", OUT)
print("Field arrays modified: NO")
