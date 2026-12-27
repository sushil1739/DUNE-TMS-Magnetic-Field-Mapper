# TMS 40 kA Finite V3 — Validated Particle-Gun Workflow

Date: 2026-12-26

## Configuration

- 40 kA Finite V3 magnetic-field map
- Six TMS steel logical volumes
- Patched shared-field-grid-cache edep-sim
- 5 GeV muon kinetic energy
- Fixed starting position and direction

## Simulation

Run from the dune-tms directory after sourcing setup_FNAL.sh.

Patched executable:
`/exp/dune/app/users/sushils/edep-sim-shared-bfield-cache/build-shared-cache/app/edep-sim`

GDML:
`/pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/nd_hall_80layers_40kA_FINITE_V3_6STEEL_ONLY.gdml`

Example command:

`edep-sim -g GDML -o OUTPUT.root -e 500 -u MACRO.mac`

Use the patched executable, not the standard edep-sim.

## Reconstruction

Isolated executable:
`~/tms_v3_validation/build_reco/app/ConvertToTMSTree`

Set:
`export LD_LIBRARY_PATH="$HOME/tms_v3_validation/build_reco/src:$LD_LIBRARY_PATH"`

Run from dune-tms:
`ConvertToTMSTree INPUT.root`

Outputs include:
- `*_TMS_RecoCandidates_Hough_Cluster1.root`
- `*_TMS_Readout.root`

## Signed-distance analysis

Working scripts are in `analysis/`.

Results for 500 mu- and 500 mu+:
- 500 generated events per charge
- 499 reconstructed mu- tracks
- 496 reconstructed mu+ tracks
- 496/499 correct mu- SD signs
- 496/496 correct mu+ SD signs
- Combined: 992/995 (99.70%)

These are preliminary fixed-configuration particle-gun results,
not a general detector charge-identification efficiency.

## Data preservation

Complete ROOT datasets are preserved separately on Fermilab
and in the Mac TMS_40kA_V3_BACKUP directory.

The ROOT files and large field map are not committed here.
The original paths and SHA256 manifests are retained.

The analysis scripts contain paths from the validated Fermilab
environment; adapt paths for new productions without changing
the preserved originals.

The patched edep-sim source/build is not included in this
checkpoint and must also be versioned for full reproducibility.
