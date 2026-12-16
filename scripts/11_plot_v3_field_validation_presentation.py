#!/usr/bin/env python3
"""Presentation diagnostic: original-supported vs final V3 map on one TMS plate.
All plots are read-only. Source-supported points (provenance=1) are already gridded
mapper values, NOT independently sampled raw FEM measurements.
"""
from pathlib import Path
import argparse, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

root = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument("--plate", type=int, default=51)
p.add_argument("--data", type=Path, default=root/"output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY")
p.add_argument("--mask", type=Path, default=root/"validation/02_geometry_masks.npz")
p.add_argument("--out", type=Path, default=root/"plots/V3_PRESENTATION_FIELD_VALIDATION")
args = p.parse_args()
if args.out.exists():
    raise SystemExit(f"STOP: refusing to overwrite {args.out}")
with np.load(args.data/"axes_mm.npz") as a:
    x,y,z = (a[k] for k in ("x_mm","y_mm","z_mm"))
    plate_at_z = a["plate_at_z"]
idx = np.flatnonzero(plate_at_z == args.plate - 1)
if not len(idx):
    raise ValueError("Requested plate not present (plate_at_z is zero based)")
iz = int(idx[len(idx)//2])
B = np.load(args.data/"B_xyz_T.npy", mmap_mode="r")
P = np.load(args.data/"provenance.npy", mmap_mode="r")
with np.load(args.mask) as a:
    shape = a["steel"].shape
    steel = np.asarray(a["steel"][iz],bool)
assert B.shape == (len(z),len(y),len(x),3)
assert P.shape == shape == B.shape[:-1]
field = np.asarray(B[iz],float)
if not np.isfinite(field).all():
    raise ValueError("Nonfinite values in plate slice")
prov = np.asarray(P[iz])
bx,by = field[:,:,0],field[:,:,1]
mag = np.linalg.norm(field,axis=-1)
planar = np.hypot(bx,by)
u = np.divide(bx,planar,out=np.zeros_like(bx),where=planar>1e-10)
v = np.divide(by,planar,out=np.zeros_like(by),where=planar>1e-10)
X,Y = np.meshgrid(x,y)
supported = steel & (prov==1)
candidate = steel & (prov!=0)
estimated = candidate & (prov!=1)
if not supported.any() or not candidate.any():
    raise ValueError("No source support or candidate steel nodes for this plate")
cmap = plt.get_cmap("viridis").copy()
cmap.set_bad("#f1f5f9")
norm = Normalize(0,2.5)
fig,axs = plt.subplots(1,2,figsize=(16,6.5),sharex=True,sharey=True)
for ax,title,mask in [
    (axs[0],"ORIGINAL-SUPPORTED GRID NODES",supported),
    (axs[1],"FINAL FINITE V3 FIELD MAP",candidate)
]:
    ax.pcolormesh(X,Y,np.ma.masked_where(~mask,mag),
                  cmap=cmap,norm=norm,shading="nearest",rasterized=True)
    subsample = np.zeros_like(mask,bool)
    subsample[::2,::2] = True
    active = mask & subsample & (planar>1e-10)
    ax.quiver(X[active],Y[active],u[active],v[active],mag[active],
              cmap=cmap,norm=norm,angles="xy",scale_units="xy",
              scale=0.0065,pivot="mid",width=0.003)
    ax.set(title=title,xlabel="GDML global X [mm]")
    ax.set_facecolor("#f1f5f9")
    ax.set_aspect("equal",adjustable="box")
    ax.grid(alpha=0.15)
axs[0].set_ylabel("GDML global Y [mm]")
s = np.zeros_like(estimated,bool)
s[::4,::4] = True
marked = estimated & s
axs[1].scatter(X[marked],Y[marked],s=12,marker="o",
               facecolors="none",edgecolors="#f97316",linewidths=0.8,
               label="Estimated nodes (sampled)")
if marked.any():
    axs[1].legend(loc="lower center",fontsize=8)
fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),
             ax=axs,shrink=0.82,pad=0.02,label="Field magnitude |B| [T]")
fig.suptitle(f"40 kA FINITE V3 | PLATE {args.plate} | Z={z[iz]:.1f} mm",
             fontsize=17,fontweight="bold",color="#0b375d")
fig.text(0.5,0.045,
         "Blue = lower |B|  •  Green = intermediate  •  Yellow = higher |B|"
         "  |  Gray = masked, NOT zero field",
         ha="center",fontsize=10)
fig.subplots_adjust(left=0.07,right=0.9,bottom=0.15,top=0.87,wspace=0.11)
args.out.mkdir(parents=True,exist_ok=False)
dest = args.out/f"40kA_V3_plate{args.plate}_source_vs_mapper_blue_green_yellow.png"
fig.savefig(dest,dpi=190)
plt.close(fig)
manifest = {
    "plate":args.plate,"z_gdml_mm":float(z[iz]),
    "original_supported_nodes":int(supported.sum()),
    "candidate_nodes":int(candidate.sum()),
    "estimated_nodes":int(estimated.sum()),
    "qualification":"Visual provenance diagnostic only; not raw FEM accuracy validation",
    "unchanged":["source mapper arrays","geometry mask","GDML"]
}
(args.out/"plot_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
print("CREATED:",dest)
print(manifest)
