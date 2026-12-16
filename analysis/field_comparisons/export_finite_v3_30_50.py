#!/usr/bin/env python3
"""Export 30/50 kA finite-V3 candidates to Edep-sim-style ASCII.

Grid ordering: X slowest, Y next, Z fastest.
Data columns: X Y Z Bx By Bz |B|.
No interpolation, field modification, or physics certification.
"""
import os
from pathlib import Path
import hashlib
import json

import numpy as np

PROJECT = Path(os.environ.get("TMS_BFIELD_DATA_ROOT", str(Path.home() / "CODES/TMS_BFIELD_DEC2026"))).expanduser().resolve() / "TMS_MAPPER_DEC09_UPDATED"
OUTPUT = PROJECT / "output"
REFERENCE = OUTPUT / (
    "40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY/"
    "Mapper_40kA_100_100_5_FINITE_V3.txt"
)

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def read_axes(folder):
    with np.load(folder / "axes_mm.npz") as a:
        return tuple(a[k].copy() for k in ("x_mm", "y_mm", "z_mm"))

def validate_axes(axes):
    expected = (100.0, 100.0, 5.0)
    for axis, step in zip(axes, expected):
        if len(axis) < 2 or not np.allclose(
            np.diff(axis), step, rtol=0, atol=1e-7
        ):
            raise RuntimeError("Incorrect grid spacing")
        if not np.all(np.isfinite(axis)):
            raise RuntimeError("Non-finite coordinate")

    return tuple(float(a[1] - a[0]) for a in axes)

if not REFERENCE.is_file():
    raise FileNotFoundError(f"Missing 40 kA reference: {REFERENCE}")

with REFERENCE.open() as f:
    reference_header = f.readline().strip()

ref_values = np.fromstring(reference_header, sep=" ")
if ref_values.size != 6:
    raise RuntimeError("Unexpected 40 kA header format")

ref_axes = read_axes(OUTPUT / (
    "40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
))
validate_axes(ref_axes)

plans = []

# Verify both datasets and output destinations before writing.
for current in (30, 50):
    folder = OUTPUT / (
        f"{current}kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
    )
    destination = folder / (
        f"Mapper_{current}kA_100_100_5_FINITE_V3.txt"
    )
    partial = folder / (
        f"Mapper_{current}kA_100_100_5_FINITE_V3.txt.incomplete"
    )
    manifest = folder / (
        f"Mapper_{current}kA_100_100_5_FINITE_V3.export.json"
    )

    for path in (destination, partial, manifest):
        if path.exists():
            raise FileExistsError(f"Refusing overwrite: {path}")

    axes = read_axes(folder)
    steps = validate_axes(axes)

    for a, b in zip(axes, ref_axes):
        if not np.array_equal(a, b):
            raise RuntimeError(
                f"{current} kA grid differs from 40 kA"
            )

    B = np.load(folder / "B_xyz_T.npy", mmap_mode="r")
    P = np.load(folder / "provenance.npy", mmap_mode="r")
    x, y, z = axes

    if B.shape != (len(z), len(y), len(x), 3):
        raise RuntimeError("Incorrect V3 array dimensions")
    if P.shape != B.shape[:3]:
        raise RuntimeError("Incorrect provenance dimensions")

    header = np.array(
        [x[0], y[0], z[0], *steps]
    )
    if not np.allclose(
        header, ref_values, rtol=0, atol=1e-6
    ):
        raise RuntimeError(
            f"{current} kA header differs from 40 kA"
        )

    plans.append((
        current, folder, destination, partial,
        manifest, axes, B
    ))

    print(f"{current} kA preflight: PASS", flush=True)

for current, folder, destination, partial, manifest, axes, B in plans:
    x, y, z = axes
    rows = 0

    print(f"\nExporting {current} kA", flush=True)

    with partial.open("x", encoding="ascii", newline="\n") as f:
        f.write(
            f"{x[0]:.12g} {y[0]:.12g} {z[0]:.12g} "
            f"{x[1]-x[0]:.12g} "
            f"{y[1]-y[0]:.12g} "
            f"{z[1]-z[0]:.12g}\n"
        )

        for ix, xv in enumerate(x):
            for iy, yv in enumerate(y):
                vectors = np.asarray(
                    B[:, iy, ix, :], dtype=np.float64
                )

                if not np.all(np.isfinite(vectors)):
                    raise RuntimeError(
                        f"Non-finite B at X={xv}, Y={yv}"
                    )

                magnitude = np.linalg.norm(
                    vectors, axis=1
                )

                block = np.column_stack((
                    np.full(len(z), xv),
                    np.full(len(z), yv),
                    z,
                    vectors,
                    magnitude
                ))

                np.savetxt(f, block, fmt="%.9g")
                rows += len(z)

            if (ix + 1) % 10 == 0:
                print(
                    f"{current} kA: X columns "
                    f"{ix+1}/{len(x)}",
                    flush=True
                )

    expected_rows = len(x) * len(y) * len(z)
    if rows != expected_rows:
        raise RuntimeError("Export row count mismatch")

    # Verify header and first/last data records.
    with partial.open() as f:
        written_header = np.fromstring(
            f.readline(), sep=" "
        )
        first = np.fromstring(f.readline(), sep=" ")

    if not np.allclose(
        written_header, ref_values, rtol=0, atol=1e-6
    ):
        raise RuntimeError("Written header mismatch")

    if first.size != 7 or not np.allclose(
        first[:3], [x[0], y[0], z[0]],
        rtol=0, atol=1e-6
    ):
        raise RuntimeError("First data row mismatch")

    with partial.open("rb") as f:
        f.seek(0, 2)
        pos = f.tell()
        while pos > 0:
            pos -= 1
            f.seek(pos)
            if f.read(1) == b"\n" and pos < f.seek(0, 2) - 1:
                f.seek(pos + 1)
                break
        last = np.fromstring(
            f.readline().decode("ascii"), sep=" "
        )

    if last.size != 7 or not np.allclose(
        last[:3], [x[-1], y[-1], z[-1]],
        rtol=0, atol=1e-6
    ):
        raise RuntimeError("Last data row mismatch")

    checksum = digest(partial)

    partial.rename(destination)

    metadata = {
        "current_kA": current,
        "status": "EXPORTED ENGINEERING CANDIDATE",
        "physics_validated": False,
        "edep_sim_certified": False,
        "source_directory": str(folder),
        "source_array": str(folder / "B_xyz_T.npy"),
        "export_file": str(destination),
        "format": "X Y Z Bx By Bz Bmag",
        "ordering": "X slowest, Y next, Z fastest",
        "grid_shape_zyxc": list(B.shape),
        "rows": rows,
        "size_bytes": destination.stat().st_size,
        "sha256": checksum,
        "limitations": [
            "Field reflection remains experimentally unvalidated",
            "Finite gap fields include engineering estimates",
            "Not yet tested with Edep-sim reader",
            "Not approved for physics production"
        ]
    }

    manifest.write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    print(f"\n{current} kA EXPORT COMPLETE")
    print("File:", destination)
    print("Rows:", rows)
    print("SHA256:", checksum)

print("\nBoth exports completed.")
print("Existing 40 kA export and all V3 arrays unchanged.")
