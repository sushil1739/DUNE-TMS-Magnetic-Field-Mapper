from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[2]
src = root / "plots/field_comparisons/40kA_V3_representative/plate_means.csv"
out = root / "plots/field_comparisons/40kA_V3_REGIONAL_REVISED"

if out.exists():
    raise SystemExit(f"STOP: results already exist: {out}")

with src.open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 80

z = np.array([float(r["z_local_mm"]) for r in rows])
t = np.array([float(r["thickness_mm"]) for r in rows])
region = np.array([r["region"] for r in rows])
full = np.array([float(r["full_B_T"]) for r in rows])
central = np.array([float(r["central_B_T"]) for r in rows])
flat = np.array([r["flat_selected"] == "True" for r in rows])

regions = [
    ("Thin", "R1: Thin", "#2563eb"),
    ("Thick", "R2: Thick", "#059669"),
    ("Double-thick", "R3: Double-thick", "#ea580c"),
]

analyses = [
    ("01_full_steel", "Full Steel", full, np.ones(80, bool), False),
    ("02_central_steel", "Central Steel", central, np.ones(80, bool), False),
    ("03_flat_central", "Flat Central Steel", central, flat, True),
]

out.mkdir(parents=True)
results = []

for filename, title, values, selected_all, is_flat in analyses:
    fig, ax = plt.subplots(figsize=(14, 6.5))

    for name, label, color in regions:
        mask = region == name
        chosen = mask & selected_all
        assert chosen.any()

        left = float(np.min(z[mask] - t[mask] / 2))
        right = float(np.max(z[mask] + t[mask] / 2))
        brep = float(np.average(values[chosen], weights=t[chosen]))

        ax.axvspan(left, right, color=color, alpha=0.065)

        ax.plot(
            z[chosen], values[chosen],
            "-o", color=color, linewidth=1.8,
            markersize=4, zorder=3
        )

        if is_flat:
            excluded = mask & ~selected_all
            ax.scatter(
                z[excluded], values[excluded],
                marker="x", color="#999999",
                s=28, alpha=0.65, zorder=2
            )

            # Dashed representative-field line only for
            # the selected flat-central steel region.
            ax.hlines(
                brep,
                float(np.min(z[chosen] - t[chosen] / 2)),
                float(np.max(z[chosen] + t[chosen] / 2)),
                color=color, linestyle="--",
                linewidth=2.0, zorder=4
            )

        ax.text(
            (left + right) / 2, 1.025,
            f"{label}\nBrep = {brep:.4f} T",
            transform=ax.get_xaxis_transform(),
            ha="center", va="bottom",
            fontsize=11, fontweight="bold",
            color=color, clip_on=False
        )

        results.append((title, name, int(chosen.sum()), brep))

    overall = float(np.average(
        values[selected_all], weights=t[selected_all]
    ))

    ax.set_xlim(-4100, 3400)
    ax.set_xlabel("Longitudinal position z [mm]", fontsize=11)
    ax.set_ylabel("Mean magnetic-field magnitude |B| [T]", fontsize=11)
    ax.set_title(
        f"40 kA V3 — {title}\n"
        f"Overall representative |B| = {overall:.4f} T",
        fontsize=15, fontweight="bold", pad=48
    )
    ax.grid(alpha=0.18)
    ax.spines[["top", "right"]].set_visible(False)

    if is_flat:
        ax.text(
            0.01, 0.015,
            "Colored: selected central steel   "
            "Gray ×: excluded tails   "
            "Dashed: flat-region representative |B|",
            transform=ax.transAxes,
            fontsize=9, color="#555555"
        )

    fig.subplots_adjust(top=0.76, bottom=0.14)
    path = out / f"{filename}.png"
    fig.savefig(path, dpi=190, bbox_inches="tight")
    plt.close(fig)
    print("CREATED:", path)

with (out / "regional_values.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["analysis", "region", "selected_plates", "Brep_T"])
    writer.writerows(results)

print("\nAll three plots generated.")
print("Original mapper and earlier plots unchanged.")
