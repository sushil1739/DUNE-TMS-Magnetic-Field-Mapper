#!/usr/bin/env python3
"""Read-only numerical audit of the new 40 kA V3 candidate."""

from pathlib import Path
import json
import numpy as np

project = Path(__file__).resolve().parents[1]
candidate = project / "output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
original = (project / "backups/PRESERVED_40kA_V3_COMPLETE"
            / "gdml_global_translated_candidate_v1")
report_file = project / "validation/11_v3_numerical_audit.json"

if report_file.exists():
    raise SystemExit(f"STOP: Report already exists: {report_file}")

with np.load(candidate / "axes_mm.npz") as a:
    x, y, z = (a[k] for k in ("x_mm", "y_mm", "z_mm"))
    plates = a["plate_at_z"]

B = np.load(candidate / "B_xyz_T.npy", mmap_mode="r")
P = np.load(candidate / "provenance.npy", mmap_mode="r")
O = np.load(original / "B_xyz_T.npy", mmap_mode="r")
V = np.load(original / "valid.npy", mmap_mode="r")

assert B.shape == O.shape == P.shape + (3,)
assert P.shape == V.shape
assert len(np.unique(plates[plates >= 0])) == 80

finite = bool(np.isfinite(B).all())
preserved = bool(np.array_equal(B[V], O[V]))
provenance_ok = bool(
    np.all(P[V] == 1)
    and np.array_equal(P == 1, V)
    and np.isin(P, [0, 1, 2, 3, 4]).all()
)

print("=== GLOBAL INTEGRITY ===")
print("All fields finite:", finite)
print("Original V3 vectors identical:", preserved)
print("Provenance consistent:", provenance_ok)

counts = {
    str(k): int(np.count_nonzero(P == k))
    for k in range(5)
}
print("Provenance counts:", counts)

# Test all 80 plate centers at four representative steel columns.
iy = int(np.argmin(np.abs(y + 1352.23)))
targets = [-3000, -1000, 1000, 3000]
ixs = [int(np.argmin(np.abs(x - q))) for q in targets]
expected = np.array([1, -1, -1, 1])

polarity_failures = []
polarity_rows = []

for plate_id in range(80):
    indices = np.flatnonzero(plates == plate_id)
    iz = int(indices[len(indices) // 2])

    by = np.asarray(B[iz, iy, ixs, 1])
    src = np.asarray(P[iz, iy, ixs])
    success = bool(np.all(by * expected > 0))

    if not success:
        polarity_failures.append(plate_id + 1)

    polarity_rows.append({
        "plate": plate_id + 1,
        "z_mm": float(z[iz]),
        "By_T": [float(v) for v in by],
        "provenance": [int(v) for v in src],
        "pass": success
    })

print("\n=== POLARITY ACROSS 80 PLATES ===")
print("Expected outer/inner/inner/outer: + - - +")
print("Passed:", 80 - len(polarity_failures), "/ 80")
print("Failed plates:", polarity_failures)

# Test observed X-reflection symmetry ONLY where both
# samples are original FEM-supported values.
center = int(np.flatnonzero(np.isclose(x, 0))[0])
symmetry = {}

for comp, name, parity in [
    (0, "Bx", "odd"),
    (1, "By", "even"),
    (2, "Bz", "even")
]:
    differences = []

    for offset in range(1, min(center + 1, len(x) - center)):
        li, ri = center - offset, center + offset

        supported = (P[:, :, li] == 1) & (P[:, :, ri] == 1)
        if not np.any(supported):
            continue

        left = np.asarray(B[:, :, li, comp])[supported]
        right = np.asarray(B[:, :, ri, comp])[supported]

        residual = (
            left + right if parity == "odd"
            else left - right
        )
        differences.append(np.abs(residual))

    values = np.concatenate(differences) if differences else np.array([])

    symmetry[name] = {
        "expected_parity": parity,
        "original_FEM_pairs": int(values.size),
        "median_residual_T": float(np.median(values)) if values.size else None,
        "p95_residual_T": float(np.percentile(values, 95)) if values.size else None,
        "max_residual_T": float(np.max(values)) if values.size else None
    }

print("\n=== X-REFLECTION SYMMETRY (ORIGINAL FEM ONLY) ===")
for name, entry in symmetry.items():
    print(
        f"{name} ({entry['expected_parity']}): "
        f"pairs={entry['original_FEM_pairs']:,}, "
        f"median={entry['median_residual_T']}, "
        f"p95={entry['p95_residual_T']}, "
        f"max={entry['max_residual_T']} T"
    )

# Field magnitudes and possible extreme values by provenance.
ranges = {}
for code, label in [
    (1, "original_V3"),
    (2, "recovered_steel"),
    (3, "longitudinal_gap_estimates"),
    (4, "central_gap_estimates")
]:
    selected = np.asarray(B[P == code], dtype=np.float64)

    if not len(selected):
        continue

    mags = np.linalg.norm(selected, axis=1)
    ranges[label] = {
        "points": int(len(mags)),
        "median_T": float(np.median(mags)),
        "p99_T": float(np.percentile(mags, 99)),
        "maximum_T": float(mags.max()),
        "above_3T": int(np.count_nonzero(mags > 3))
    }

print("\n=== FIELD MAGNITUDES BY SOURCE ===")
for name, entry in ranges.items():
    print(name, entry)

report = {
    "candidate": str(candidate),
    "status": "NUMERICAL AUDIT — NOT PHYSICS CERTIFICATION",
    "integrity": {
        "finite": finite,
        "original_V3_preserved": preserved,
        "provenance_consistent": provenance_ok,
    },
    "provenance_counts": counts,
    "polarity": {
        "passed_plates": 80 - len(polarity_failures),
        "failed_plates": polarity_failures,
        "results": polarity_rows
    },
    "symmetry": symmetry,
    "field_magnitudes": ranges,
    "limitations": [
        "Polarity sampled at representative positions, not every steel node.",
        "Symmetry residuals are diagnostics, not automatic physics pass criteria.",
        "Air-gap and recovered fields remain estimated.",
        "Cubic interpolation on this candidate not yet tested.",
        "No compiled Edep-sim or physics validation performed."
    ]
}

report_file.write_text(json.dumps(report, indent=2) + "\n")

print("\nSaved:", report_file)
print("Original mapper files modified: NO")
