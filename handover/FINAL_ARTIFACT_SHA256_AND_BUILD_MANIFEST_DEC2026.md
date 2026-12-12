# Verified finite-V3 artifact and EDep-sim manifest (2026-12-12)

**Scope:** Preliminary engineering handover for Tracy. Not certified FEM/physics validation.

PNFS: `/pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/`

## Final field maps
All three passed 7-column, finite-data and full 77×51×1455 coordinate-order checks: 5,713,785 valid rows, zero invalid rows, zero mismatches. Header `-3800 -3852.23 11205 100 100 5`. Maps are stored on PNFS, not GitHub.

```text
d81f53e81e9ce3aa332e7f41634048d27e880afc0796a3a1ed5d2c7deac8816a  Mapper_30kA_100_100_5_FINITE_V3.txt
0983aaefc53461eb56cd1ea4c0f0dce361718f3ed62981bc65306362319288b3  Mapper_40kA_100_100_5_FINITE_V3.txt
277c558bef00c9f1e39caf0807a17e3ee25af19e5b8cf4ef662d100137e6160f  Mapper_50kA_100_100_5_FINITE_V3.txt
```

## Final GDML files
These FNAL SHA256 values **exactly match** the six copies committed to `gdml/final_finite_v3/` on this branch.

```text
f70a8e73973f0c0323a77e28ec0c31dfe84a1c048e9fe6bc87933bb4da263d81  nd_hall_80layers_30kA_FINITE_V3_6STEEL_ONLY.gdml
22a733b3c84a192fa0d3e49e08b4432059005f2dda5ea98c828194e1f1c571f7  nd_hall_80layers_30kA_FINITE_V3_volTMS.gdml
b0da0a59c6199c33a85c6c04d883fcdf7ee6fb62dff10779a1f56fa0cae03a65  nd_hall_80layers_40kA_FINITE_V3_6STEEL_ONLY.gdml
fb29dd265278c5e9511b0dc7c408efd9bf8b939ba80baa7f85621fe99bb67d3d  nd_hall_80layers_40kA_FINITE_V3_volTMS.gdml
a1f15a13eb71254dd61b6dfb9ea0437ca0ebac5f1f836df964354b713fe560a1  nd_hall_80layers_50kA_FINITE_V3_6STEEL_ONLY.gdml
92615a2abba12f22b368f110c5c29bc1065abfe7b62b5cbaa0cd1bd7ddd99c52  nd_hall_80layers_50kA_FINITE_V3_volTMS.gdml
```

## EDep-sim shared cache (draft PR #3)
- FNAL source worktree: `/exp/dune/app/users/sushils/edep-sim-shared-bfield-cache`
- Exact commit: `6f7b43519453d9b6d7f25371ca28761ec2164516`; original base `0a6975949368dc50c4802f1511f4bbd52d5b7cf9`
- Patch SHA256: `98f5cd4545463cba7522b8a7c228d6f8202eabdb730a75ff0737f958f7d7fd33`
- Executable: `build-shared-cache/app/edep-sim`
- Executable SHA256: `85b3f0d140f22cce94a225a7c6c6bf78820225bb8d2bc10dc57cf86d068a794f`
- CMake Debug, C++ compiler `/usr/bin/c++`.
- Historic 40 kA six-steel run: 20/20 events, one ASCII map read, 319 cache reuses, ~392 MiB peak RSS. Not a controlled performance benchmark.

## Muon-step diagnostic
- FNAL source worktree: `/exp/dune/app/users/sushils/edep-sim-field-diagnostic`
- Commit: `97eab7f121139caef3d80e9b1a81dfcccc896efb`
- Source patch already archived under `edep_sim_patch/muon_field_diagnostic/` on this PR.
- Source patch SHA256: `e9c2f7783c02223a61ed52313b965073839df1fe7502baa8319e8d0c8f9be1b5`
- Executable: `build-field-diagnostic/app/edep-sim`
- Executable SHA256: `6a440a86bde6e5e642cb3974b69be3021f6c85b08e52723fcc342c0cac87ea9a`
- Existing source and executable located; checksum identifies binary, not independently reproducible build.

## Preserved FNAL results
Base: `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/`
```text
7fb3433da5387ece2cec69bc71c6c114858d4d46729a7dcb0e965ae39786bfe8  FIELD_AT_MUON_STEPS_30kA_SIXSTEEL_N1_V1/MUON_FIELD_STEPS.csv
a084e563bb3889d80cf93534ffc6de63d696e40e971f5b4459f6df80e73bbdd6  FIELD_AT_MUON_STEPS_40kA_SIXSTEEL_N1_V2/MUON_FIELD_STEPS.csv
cad0905763e7cd380deb427a2c625a6aca98c86f87ef3739589ce4aef163cd84  FIELD_AT_MUON_STEPS_50kA_SIXSTEEL_N1_V1/MUON_FIELD_STEPS.csv
```
Counts excluding CSV header: 629 / 545 / 622 primary muon steps for 30 / 40 / 50 kA; no nonzero field at sampled non-steel positions in these six-steel tests. See `validation/30_40_50kA_sixsteel_muon_step_results_DEC2026.md`. These are different trajectories.

## Reverify
- FNAL: `sha256sum /pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/Mapper_*FINITE_V3.txt`
- FNAL: `sha256sum /pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/nd_hall_80layers_*FINITE_V3_*.gdml`
- Mac: `shasum -a 256 gdml/final_finite_v3/*.gdml`

## Remaining scientific and operational limitations
Independent FEM-to-map matched-global-coordinate accuracy, physical fringe fields and boundary interpretation, cache-versus-original interpolation equivalence, and production-scale qualification remain open. Source data and large FNAL outputs are external dependencies. PRs #3 and #4 remain draft for review. Do not merge/claim production physics sign-off based only on these checks.
