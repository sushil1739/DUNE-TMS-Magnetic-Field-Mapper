#!/usr/bin/env python3
"""Compare pre-step muon field records and produce a tabulated evidence summary.

Run on FNAL; reads existing CSV and log output only, writes nothing.
Not a FEM comparison: FEM comparison requires identified mesh-element coordinates,
value interpretations and coordinate transformations.
"""
import csv
import math
from pathlib import Path

BASE=Path("/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION")
CONFIGS={
    "six-steel": BASE/"FIELD_AT_MUON_STEPS_40kA_SIXSTEEL_N1_V2/MUON_FIELD_STEPS.csv",
    "volTMS": BASE/"FIELD_AT_MUON_STEPS_40kA_VOLTMS_N1_V1/MUON_FIELD_STEPS.csv",
}
for name, path in CONFIGS.items():
    with path.open(newline="") as f:
        rows=list(csv.DictReader(f))
    assert rows, f"Empty dataset: {path}"
    print("\n",name,"rows=",len(rows))
    for key in ("SteelTMS","NON_STEEL"):
        selected=[r for r in rows if (r["material"]=="SteelTMS") == (key=="SteelTMS")]
        values=[(float(r["Bmag_T"]),float(r["By_T"]),float(r["step_length_mm"])/1000) for r in selected]
        assert all(all(math.isfinite(v) for v in triple) and triple[2]>=0 for triple in values)
        print(key,"steps",len(selected),
              "nonzero",sum(abs(mag)>1e-6 for mag,by,ds in values),
              "path_m",sum(ds for mag,by,ds in values),
              "sum_absBds_Tm",sum(mag*ds for mag,by,ds in values),
              "sum_Byds_Tm",sum(by*ds for mag,by,ds in values))
print("\nNOTE: different trajectories and pre-step sampling; not matched spatial points or exact numerical field integrals.")
