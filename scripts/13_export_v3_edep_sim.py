#!/usr/bin/env python3
"""Export finite 40 kA candidate to Edep-sim ASCII grid format."""

from pathlib import Path
import hashlib
import json
import numpy as np

project = Path(__file__).resolve().parents[1]
source = project / "output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
out = source / "Mapper_40kA_100_100_5_FINITE_V3.txt"
partial = out.with_suffix(".txt.incomplete")

if out.exists() or partial.exists():
    raise SystemExit("STOP: Export already exists; refusing overwrite")

with np.load(source / "axes_mm.npz") as a:
    x, y, z = (a[k] for k in ("x_mm", "y_mm", "z_mm"))

B = np.load(source / "B_xyz_T.npy", mmap_mode="r")

assert B.shape == (len(z), len(y), len(x), 3)
assert np.all(np.isfinite(B))

dx, dy, dz = (
    float(x[1] - x[0]),
    float(y[1] - y[0]),
    float(z[1] - z[0])
)

for axis, step in ((x, dx), (y, dy), (z, dz)):
    assert np.allclose(np.diff(axis), step, atol=1e-7)

rows_written = 0
h = hashlib.sha256()

try:
    with partial.open("w", encoding="ascii", newline="\n") as f:
        f.write(
            f"{x[0]:.12g} {y[0]:.12g} {z[0]:.12g} "
            f"{dx:.12g} {dy:.12g} {dz:.12g}\n"
        )

        # Edep-sim order: X slowest, Y next, Z fastest.
        for ix, xv in enumerate(x):
            for iy, yv in enumerate(y):
                vectors = np.asarray(B[:, iy, ix, :], dtype=np.float64)
                magnitude = np.linalg.norm(vectors, axis=1)

                block = np.column_stack((
                    np.full(len(z), xv),
                    np.full(len(z), yv),
                    z,
                    vectors,
                    magnitude
                ))

                np.savetxt(f, block, fmt="%.9g")
                rows_written += len(z)

            print(f"Exported X slice {ix+1}/{len(x)}", flush=True)

    expected = len(x) * len(y) * len(z)
    if rows_written != expected:
        raise RuntimeError(f"Row count mismatch: {rows_written} != {expected}")

    # Verify the serialized data, not merely the source array.
    with partial.open("r", encoding="ascii") as f:
        header = np.fromstring(f.readline(), sep=" ")
        if len(header) != 6:
            raise RuntimeError("Invalid header")

        checked = 0
        for line in f:
            values = np.fromstring(line, sep=" ")
            if len(values) != 7 or not np.all(np.isfinite(values)):
                raise RuntimeError(f"Invalid data row {checked + 1}")
            checked += 1

    if checked != expected:
        raise RuntimeError(f"Serialized row count: {checked} != {expected}")

    with partial.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)

    partial.rename(out)

except Exception:
    print("Export not finalized. Original arrays unchanged.")
    raise

report = {
    "status": "ASCII EXPORTED — NOT EDEP-SIM OR PHYSICS CERTIFIED",
    "file": str(out),
    "rows": rows_written,
    "grid_shape_xyz": [len(x), len(y), len(z)],
    "grid_spacing_mm": [dx, dy, dz],
    "ordering": "X outermost, Y middle, Z fastest",
    "sha256": h.hexdigest(),
    "bytes": out.stat().st_size,
    "source_arrays_modified": False
}

(source / "export_metadata.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n=== EDEP-SIM ASCII EXPORT COMPLETE ===")
print("File:", out)
print("Rows:", f"{rows_written:,}")
print("Size:", f"{out.stat().st_size / 1e9:.3f} GB")
print("SHA-256:", h.hexdigest())
print("Non-finite serialized values: 0")
print("Original field arrays modified: NO")
