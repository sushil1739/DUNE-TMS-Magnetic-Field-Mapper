#!/usr/bin/env python3
"""Four-panel TMS magnetic-field diagnostics.

Based on the plot_maps() layout in build_40ka_dualgrid_v1.py.
Uses the NEW central-symmetry candidate and existing GDML steel mask.

Produces:
  - Original FEM-supported field only
  - Full candidate steel field, with estimated nodes distinguished

No mapper arrays or GDML files are modified.
"""

from pathlib import Path
import json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

PROJECT = Path(__file__).resolve().parents[1]
DATA = (
    PROJECT / "output"
    / "40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
)
MASK_FILE = PROJECT / "validation/02_geometry_masks.npz"
OUT = PROJECT / "plots/MASKED_V3_CENTRAL_SYMMETRY"

if not DATA.is_dir():
    raise SystemExit(f"Missing mapper: {DATA}")
if OUT.exists():
    raise SystemExit(f"STOP: Plot directory already exists: {OUT}")

with np.load(DATA / "axes_mm.npz") as a:
    x = a["x_mm"]
    y = a["y_mm"]
    z = a["z_mm"]
    plate_at_z = a["plate_at_z"]

B = np.load(DATA / "B_xyz_T.npy", mmap_mode="r")
P = np.load(DATA / "provenance.npy", mmap_mode="r")

with np.load(MASK_FILE) as a:
    steel = a["steel"]

assert B.shape == P.shape + (3,)
assert P.shape == steel.shape
assert np.all(np.isfinite(B))

# Plate 51, in the 40 mm thick region.
plate_number = 51
indices = np.flatnonzero(plate_at_z == plate_number - 1)
if not len(indices):
    raise RuntimeError("Plate 51 not found")

iz = int(indices[len(indices) // 2])

X, Y = np.meshgrid(x, y)
field = np.asarray(B[iz], dtype=np.float64)
prov = np.asarray(P[iz])
steel_xy = np.asarray(steel[iz])

Bx = field[:, :, 0]
By = field[:, :, 1]
magnitude = np.linalg.norm(field, axis=-1)
in_plane = np.hypot(Bx, By)

# Unit arrows preserve direction; heatmap/color preserves |B|.
U = np.divide(
    Bx, in_plane,
    out=np.zeros_like(Bx),
    where=in_plane > 1e-10
)
V = np.divide(
    By, in_plane,
    out=np.zeros_like(By),
    where=in_plane > 1e-10
)

CMAP = plt.get_cmap("viridis").copy()
CMAP.set_bad("#d0d0d0")

OUT.mkdir(parents=True, exist_ok=False)

def make_figure(mode):
    if mode == "original":
        # Only genuine V3 field samples within GDML steel.
        supported = steel_xy & (prov == 1)
        descriptor = "ORIGINAL V3 FEM SUPPORT"
    else:
        # Full finite candidate inside GDML steel.
        supported = steel_xy & (prov != 0)
        descriptor = "FINITE CANDIDATE; ESTIMATES INCLUDED"

    fig, axs = plt.subplots(
        2, 2, figsize=(15, 12),
        constrained_layout=True
    )

    results = {}

    for row, view in enumerate(("quarter", "full")):
        if view == "quarter":
            domain = (X >= 0) & (Y >= -1352.23)
        else:
            domain = np.ones_like(steel_xy, dtype=bool)

        active = supported & domain & (in_plane > 1e-10)

        # Heat map: gray means masked/undefined in this view,
        # NEVER an assertion of B = 0.
        heat_values = np.ma.masked_where(
            ~supported | ~domain, magnitude
        )

        heat = axs[row, 1].pcolormesh(
            X, Y, heat_values,
            cmap=CMAP,
            vmin=0, vmax=2.5,
            shading="nearest",
            rasterized=True
        )

        # Show direction using the same grid as the actual mapper.
        # Keep a 200 mm arrow spacing for readability.
        stride = 2
        arrow_mask = np.zeros_like(active)
        arrow_mask[::stride, ::stride] = True
        arrow_mask &= active

        axs[row, 0].quiver(
            X[arrow_mask],
            Y[arrow_mask],
            U[arrow_mask],
            V[arrow_mask],
            magnitude[arrow_mask],
            cmap=CMAP,
            clim=(0, 2.5),
            angles="xy",
            scale_units="xy",
            scale=0.008,
            width=0.0036,
            pivot="mid"
        )

        # Mark estimated nodes sparsely on the full-candidate
        # heatmap so estimated data cannot masquerade as FEM.
        if mode == "candidate":
            estimated = (
                steel_xy & domain & (prov >= 2)
                & (prov <= 4)
            )
            sparse = np.zeros_like(estimated)
            sparse[::4, ::4] = True
            estimated &= sparse

            axs[row, 1].scatter(
                X[estimated],
                Y[estimated],
                s=7, c="black",
                marker=".",
                alpha=0.6,
                label="Estimated field (sampled markers)"
            )
            axs[row, 1].legend(
                loc="lower right",
                fontsize=7,
                framealpha=0.85
            )

        axs[row, 0].set_title(
            f"{view.title()}: in-plane B direction"
        )
        axs[row, 1].set_title(
            f"{view.title()}: |B| [T]"
        )

        for ax in axs[row]:
            ax.set_aspect("equal", adjustable="box")
            ax.set_facecolor("#d0d0d0")
            ax.set_xlabel("GDML global X [mm]")
            ax.set_ylabel("GDML global Y [mm]")

            # Explicitly outline the central gap.
            ax.axvline(
                -10, color="black",
                linewidth=0.5, alpha=0.5
            )
            ax.axvline(
                10, color="black",
                linewidth=0.5, alpha=0.5
            )

            if view == "quarter":
                ax.set_xlim(0, 3800)
                ax.set_ylim(-1352.23, 1200)
            else:
                ax.set_xlim(-3900, 3900)
                ax.set_ylim(-3900, 1250)

        fig.colorbar(
            heat, ax=axs[row, 1],
            label="|B| [T]"
        )

        results[view] = {
            "supported_grid_nodes": int(
                np.count_nonzero(supported & domain)
            ),
            "estimated_grid_nodes": int(
                np.count_nonzero(
                    steel_xy & domain & (prov >= 2)
                    & (prov <= 4)
                )
            )
        }

    fig.suptitle(
        "40 kA TMS magnetic-field diagnostics — "
        "100 × 100 × 5 mm\n"
        f"Plate {plate_number}, Z={z[iz]:.1f} mm | "
        f"{descriptor}\n"
        "Gray = masked in this view, not measured zero field",
        fontsize=14
    )

    filename = OUT / (
        f"plate51_quarter_full_{mode}_diagnostic.png"
    )

    fig.savefig(filename, dpi=200, facecolor="white")
    plt.close(fig)

    print("Saved:", filename)
    return results

original_results = make_figure("original")
candidate_results = make_figure("candidate")

report = {
    "source_mapper": str(DATA),
    "source_plotting_reference":
        "scripts/build_40ka_dualgrid_v1.py :: plot_maps",
    "plate_number": plate_number,
    "z_world_mm": float(z[iz]),
    "field_components": ["Bx", "By", "Bz"],
    "field_array_modified": False,
    "gdml_modified": False,
    "original_support": original_results,
    "finite_candidate": candidate_results,
    "notes": [
        "The original-support plot hides all estimated field values.",
        "The candidate plot shows recovered field within GDML steel.",
        "Estimated nodes are sampled as black markers on heatmaps.",
        "Only steel-grid points are displayed.",
        "No FEM source-geometry boundary is independently validated here.",
        "100 mm X spacing cannot resolve the 20 mm central gap.",
        "This is visualization, not physical field certification."
    ]
}

(OUT / "plot_manifest.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\nPLOTS COMPLETED")
print("Directory:", OUT)
print("Mapper arrays modified: NO")
print("GDML modified: NO")
