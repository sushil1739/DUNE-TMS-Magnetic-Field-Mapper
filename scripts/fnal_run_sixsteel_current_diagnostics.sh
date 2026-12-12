#!/usr/bin/env bash
# Run 1 primary muon with 30/40/50 kA six-steel field assignments.
# Requires an existing diagnostic EDep-sim build, the FNAL macros and GDMLs.
# Run on FNAL from an environment where 'edep-sim' resolves to the installed binary.
# Usage: bash scripts/fnal_run_sixsteel_current_diagnostics.sh
# SAFETY: unique output folder; never reuse/overwrite existing simulations.
set -euo pipefail
BASE="/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION"
SRC="/exp/dune/app/users/sushils/edep-sim-field-diagnostic"
MAPDIR="/pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED"
EXE="$SRC/build-field-diagnostic/app/edep-sim"
MACRO="$BASE/muon_minus_5GeV_40kA_SEED123456.mac"
test -x "$EXE"
test -f "$MACRO"
command -v edep-sim >/dev/null
ORIGINAL="$(command -v edep-sim)"
export EDEPSIM_ROOT="$(dirname "$(dirname "$(readlink -f "$ORIGINAL")")")"
for kA in 30 40 50; do
  GDML="$MAPDIR/nd_hall_80layers_${kA}kA_FINITE_V3_6STEEL_ONLY.gdml"
  OUT="$BASE/FIELD_AT_MUON_STEPS_${kA}kA_SIXSTEEL_N1_COMPARABLE_V1"
  test -f "$GDML" || { echo "Missing $GDML" >&2; exit 1; }
  if [ -e "$OUT" ]; then
    echo "Refusing to reuse output directory: $OUT" >&2
    exit 1
  fi
  mkdir "$OUT"
  {
    printf '%s\n' '/run/initialize'
    cat "$MACRO"
  } > "$OUT/muon_diagnostic_initialized.mac"
  export EDEPSIM_MUON_FIELD_CSV="$OUT/MUON_FIELD_STEPS.csv"
  "$EXE" -g "$GDML" -o "$OUT/muon_minus_5GeV.root" -e 1 \
    "$OUT/muon_diagnostic_initialized.mac" > "$OUT/edep_sim.log" 2>&1
  python3 - "$OUT" "$kA" <<'PY'
import csv, math, sys
from pathlib import Path
from collections import Counter
d=Path(sys.argv[1]); current=sys.argv[2]
log=(d/"edep_sim.log").read_text(errors="replace")
assert "Number of events = 1" in log and "BeamOn ignored" not in log, "No completed event"
with (d/"MUON_FIELD_STEPS.csv").open() as f:
    rows=list(csv.DictReader(f))
assert rows, "Missing steps"
steel=[r for r in rows if r["material"]=="SteelTMS"]
nonsteel=[r for r in rows if r["material"]!="SteelTMS"]
assert steel, "Muon missed all steel"
vals=lambda a: sum(float(r["Bmag_T"])*float(r["step_length_mm"])/1000 for r in a)
assert all(math.isfinite(float(r["Bmag_T"])) for r in rows)
print(current,"kA steps",len(rows),"steel",len(steel),"nonsteel",len(nonsteel),
      "steel_abs_Bds_Tm",round(vals(steel),6),
      "nonsteel_abs_Bds_Tm",round(vals(nonsteel),6))
if any(abs(float(r["Bmag_T"]))>1e-6 for r in nonsteel):
    raise SystemExit("Unexpected nonzero non-steel field in 6-steel setup")
PY
done
echo "PASS: three one-event comparisons complete; inspect logs and compare map provenance before drawing physics conclusions."
