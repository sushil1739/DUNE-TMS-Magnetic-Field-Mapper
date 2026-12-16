#!/usr/bin/env python3
"""Read-only quiver visualizations of the exported 40 kA Finite V3 ASCII map.

The ASCII coordinates are the mapped GDML-world coordinates. DO NOT add
the original FEM source-to-GDML offset a second time.
Makes separate full transverse and positive-X/upper-Y quarter figures.
No claims of geometry masking or independent FEM validation are made:
zero vectors are hidden, but zeros do not identify steel boundaries.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--map", dest="mapfile", type=Path,
               default=Path("/pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/Mapper_40kA_100_100_5_FINITE_V3.txt"))
p.add_argument("--z-mm", type=float, default=14880.0,
               help="GDML global Z; 14880 mm corresponds to the previously studied plate 51")
p.add_argument("--out", type=Path, default=Path.home()/"TMS_40kA_FINITE_V3_QUIVERS_CLEAN")
p.add_argument("--stride", type=int, default=2)
p.add_argument("--vmax", type=float, default=2.5)
args = p.parse_args()
if args.stride < 1 or args.vmax <= 0:
    p.error("stride must be >=1 and vmax >0")
if args.out.exists():
    p.error(f"Refusing to overwrite existing output directory: {args.out}")
if not args.mapfile.is_file():
    p.error(f"Map not found: {args.mapfile}")

# Stream ASCII rather than load the 350 MB map into memory.
# Each 7-column data record is: x, y, z, Bx, By, Bz, |B|.
rows = []
with args.mapfile.open("rt") as fh:
    header = fh.readline().split()
    if len(header) != 6:
        raise ValueError(f"Expected six-column grid header, got {header}")
    x0,y0,z0,dx,dy,dz = map(float, header)
    k = (args.z_mm-z0)/dz
    if abs(k-round(k)) > 1e-6:
        raise ValueError("Requested Z is not on the exported 5 mm grid")
    for n,line in enumerate(fh, start=2):
        parts = line.split()
        if not parts:
            continue
        if len(parts) != 7:
            raise ValueError(f"Line {n}: expected seven columns")
        if abs(float(parts[2])-args.z_mm) < 1e-5:
            rows.append([float(v) for v in parts])
if not rows:
    raise ValueError(f"No map rows found for Z={args.z_mm} mm")
data = np.asarray(rows,dtype=float)
xgrid = np.unique(data[:,0])
ygrid = np.unique(data[:,1])
if len(xgrid)*len(ygrid) != len(data):
    raise ValueError("Selected Z slice has incomplete or duplicate X/Y nodes")
# Place rows on explicit grid regardless of ASCII iteration order.
ix = np.searchsorted(xgrid,data[:,0])
iy = np.searchsorted(ygrid,data[:,1])
field = np.empty((len(ygrid),len(xgrid),3),dtype=float)
field[iy,ix] = data[:,3:6]
if not np.isfinite(field).all():
    raise ValueError("Nonfinite B on selected slice")
bx,by,bz = (field[:,:,j] for j in range(3))
magnitude = np.linalg.norm(field,axis=-1)
plane = np.hypot(bx,by)
U = np.divide(bx,plane,out=np.zeros_like(bx),where=plane>1e-10)
V = np.divide(by,plane,out=np.zeros_like(by),where=plane>1e-10)
X,Y = np.meshgrid(xgrid,ygrid)
cmap = plt.get_cmap("viridis").copy()
norm=Normalize(vmin=0,vmax=args.vmax)
center_y=-1352.23
# One-cell nonzero-support interior mask (NOT a true GDML steel mask).
support = plane > 1e-10
interior = np.zeros_like(support, dtype=bool)
interior[1:-1,1:-1] = (
    support[1:-1,1:-1] &
    support[:-2,:-2] & support[:-2,1:-1] & support[:-2,2:] &
    support[1:-1,:-2] & support[1:-1,2:] &
    support[2:,:-2] & support[2:,1:-1] & support[2:,2:]
)


def render(view,region):
    fig,ax=plt.subplots(figsize=(11,7))
    ax.set_facecolor("#f3f5f8")
    valid = region & interior
    sample=np.zeros_like(valid,dtype=bool)
    sample[::args.stride,::args.stride]=True
    selected=valid & sample
    if not np.any(selected):
        raise ValueError(f"No vectors in {view} selection")
    q=ax.quiver(X[selected],Y[selected],U[selected],V[selected],
                magnitude[selected],cmap=cmap,norm=norm,
                angles="xy",scale_units="xy",scale=0.006,
                width=0.0038,pivot="mid")
    fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=ax,
                 label="Magnetic-field magnitude |B| [T]",shrink=0.86,pad=0.02)
    if view=="quarter":
        ax.set_xlim(0,3800)
        ax.set_ylim(center_y,1200)
    else:
        ax.set_xlim(-3900,3900)
        ax.set_ylim(-3900,1250)
    ax.set_aspect("equal",adjustable="box")
    ax.set_xlabel("GDML global X [mm]")
    ax.set_ylabel("GDML global Y [mm]")
    ax.set_title(f"40 kA FINITE V3 | Z={args.z_mm:g} mm | {view.title()} transverse field",
                 fontsize=15,weight="bold",color="#123b5a",pad=14)
    ax.grid(alpha=0.16)
    fig.subplots_adjust(left=0.12,right=0.87,top=0.88,bottom=0.13)
    path=args.out/f"40kA_FINITE_V3_z{int(round(args.z_mm))}_{view}_quiver_clean.png"
    fig.savefig(path,dpi=200,facecolor="white")
    plt.close(fig)
    print("CREATED:",path)
    return {"view":view,"nonzero_inplane_nodes":int(valid.sum()),
            "arrows":int(selected.sum()),"max_magnitude_T":float(magnitude[valid].max())}

quarter = (X>=0)&(Y>=center_y)
full=np.ones_like(quarter,dtype=bool)
# Create directory only after input validation.
args.out.mkdir(parents=True,exist_ok=False)
results=[render("quarter",quarter),render("full",full)]
manifest={"source_map":str(args.mapfile),"z_world_mm":args.z_mm,
          "header":header,"vector_components":"Bx By Bz",
          "no_extra_coordinate_offset":True,
          "legend":"One-cell support-edge filtering; not a GDML steel mask",
          "validation_limit":"Directional visualization of exported V3 only",
          "plots":results}
(args.out/"plot_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
print("Input field map changed: NO")
