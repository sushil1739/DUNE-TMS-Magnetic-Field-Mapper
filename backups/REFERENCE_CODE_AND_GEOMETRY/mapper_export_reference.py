#!/usr/bin/env python3
"""Export two existing 40 kA full-TMS diagnostic grids to clearly named ASCII mapper files.

Run from TMS_BFIELD_DEC2026 project root:
    ./.venv/bin/python scripts/export_40ka_mapper_txt.py

Columns: X Y Z Bx By Bz Bmag. Coordinates are millimetres, field is tesla.
Output uses z-fastest/y-next/x-slowest ordering and the legacy six-number grid
header. Unsupported coordinates are explicitly NaN and must NOT be treated as
zero field. Files are NOT suitable for edep-sim until the full magnetic-field
coverage, GDML frame/symmetry, and physical validity issues are resolved.
"""
from pathlib import Path
import numpy as np

ROOT = Path("output/40kA/dualgrid_element_v1")
DEST = Path("output/40kA/FINAL_MAPPERS")


def export_one(spacing: int, input_dir: Path, output: Path):
    if output.exists():
        raise FileExistsError(f"Already exists, will not overwrite: {output}")
    partial = output.with_suffix(output.suffix + ".partial")
    if partial.exists():
        raise FileExistsError(f"Incomplete earlier export exists: {partial}")

    axes_file = input_dir / "axes_mm.npz"
    b_file = input_dir / "B_xyz_T.npy"
    v_file = input_dir / "valid.npy"
    for src in (axes_file, b_file, v_file):
        if not src.is_file():
            raise FileNotFoundError(f"Missing mapper data: {src}")

    with np.load(axes_file, allow_pickle=False) as axes:
        x = axes["x_mm"]
        y = axes["y_mm"]
        z = axes["z_mm"]
    B = np.load(b_file, mmap_mode="r", allow_pickle=False)
    valid = np.load(v_file, mmap_mode="r", allow_pickle=False)
    nx, ny, nz = len(x), len(y), len(z)
    if B.shape != (nz, ny, nx, 3) or valid.shape != (nz, ny, nx):
        raise ValueError(f"Unexpected shapes: B={B.shape}, valid={valid.shape}")
    for axis, step, name in ((x, spacing, "X"), (y, spacing, "Y"), (z, 5, "Z")):
        if not np.allclose(np.diff(axis), step, atol=1e-7):
            raise ValueError(f"Nonuniform {name} axis")
    if not np.all(np.isfinite([x[0], y[0], z[0]])):
        raise ValueError("Invalid axes")

    dest_cols_y = np.repeat(y, nz)
    dest_cols_z = np.tile(z, ny)
    n_valid, n_invalid = 0, 0
    output.parent.mkdir(parents=True, exist_ok=True)
    print(f"Exporting {output.name}: {nx*ny*nz:,} rows", flush=True)

    with partial.open("x", encoding="utf-8") as f:
        f.write("# TMS 40 kA FULL diagnostic magnetic-field mapper\n")
        f.write("# NOT EDEP-SIM READY: provisional full-detector sign/reflection convention\n")
        f.write("# NOT EDEP-SIM READY: source values show interface jumps and reconstructed divergence\n")
        f.write("# NaN means NO SOURCE FIELD AVAILABLE; never silently replace with zero\n")
        f.write(f"# shape {nx} {ny} {nz}\n")
        f.write("# units position=mm field=tesla\n")
        f.write("# data_columns x y z Bx By Bz Bmag\n")
        f.write("# order=z-fastest,y-next,x-slowest\n")
        f.write(f"{x[0]:.10g} {y[0]:.10g} {z[0]:.10g} {spacing} {spacing} 5\n")

        for ix, xvalue in enumerate(x):
            # Memory stays small: read only one x-plane at a time.
            b = np.asarray(B[:, :, ix, :]).transpose(1, 0, 2).reshape(-1, 3)
            mask = np.asarray(valid[:, :, ix]).T.reshape(-1)
            if np.any(~np.isfinite(b[mask])):
                raise ValueError(f"Nonfinite field at supported points: x index {ix}")
            if np.any(~np.isnan(b[~mask])):
                raise ValueError(f"Unsupported point not NaN: x index {ix}")
            n_valid += int(mask.sum())
            n_invalid += int((~mask).sum())
            bmag = np.linalg.norm(b, axis=1)
            rows = np.column_stack((
                np.full(ny*nz, xvalue), dest_cols_y, dest_cols_z, b, bmag
            ))
            np.savetxt(f, rows, fmt=("%.8g",)*7)
            if (ix+1) % 25 == 0 or ix+1 == nx:
                print(f"  {ix+1}/{nx} X planes", flush=True)

    if n_valid + n_invalid != nx * ny * nz:
        raise ValueError("Exported row count mismatch")
    partial.replace(output)
    print(f"SAVED: {output.resolve()}")
    print(f"  Valid = {n_valid:,}; undefined (NaN) = {n_invalid:,}")
    print(f"  Size = {output.stat().st_size / (1024**3):.2f} GiB\n")


def main():
    # Preflight: ensure all input grids are present and output files are new.
    for d in (50, 100):
        src = ROOT / f"mapper_{d}x{d}x5mm_v1" / "full_gdml_candidate"
        out = DEST / f"TMS_BFIELD_40kA_FULL_{d}x{d}x5mm.txt"
        if not all((src / f).exists() for f in ("axes_mm.npz", "B_xyz_T.npy", "valid.npy")):
            raise FileNotFoundError(f"Incomplete source grid: {src}")
        if out.exists() or out.with_suffix(".txt.partial").exists():
            raise FileExistsError(f"Existing output or partial file: {out}")
    for d in (50, 100):
        src = ROOT / f"mapper_{d}x{d}x5mm_v1" / "full_gdml_candidate"
        out = DEST / f"TMS_BFIELD_40kA_FULL_{d}x{d}x5mm.txt"
        export_one(d, src, out)
    print("Both diagnostic text mappers exported successfully.")
    print("Do not feed either file to edep-sim while NaNs and source-field issues remain.")


if __name__ == "__main__":
    main()
