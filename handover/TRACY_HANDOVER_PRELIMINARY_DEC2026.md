# Tracy handover — DUNE TMS finite-V3 field-mapper validation (preliminary)

**State (updated 2026-12-12):** preliminary engineering validation; *not* a certified physical field model. The shared-cache patch is archived in draft PR #3; the diagnostic patch, final GDMLs, three-current results and SHA256/build manifest are now archived in this handover PR. Raw large maps and simulation outputs remain on FNAL. See `handover/FINAL_ARTIFACT_SHA256_AND_BUILD_MANIFEST_DEC2026.md` for current artifact identity and paths.

## Field map and geometry deliverables

PNFS root:
`/pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/`

For I = 30, 40, 50 kA, field map `Mapper_{I}kA_100_100_5_FINITE_V3.txt` (77×51×1455 points, 100×100×5 mm grid) and two GDML variants:
- `nd_hall_80layers_{I}kA_FINITE_V3_volTMS.gdml` — magnetic field on parent volTMS.
- `nd_hall_80layers_{I}kA_FINITE_V3_6STEEL_ONLY.gdml` — magnetic field on six steel logical volumes.

The six volumes: `thinvolTMS`, `thinvol2TMS`, `thickvolTMS`, `thickvol2TMS`, `doublevolTMS`, `doublevol2TMS`. Plate distribution 34 thin at 15 mm, 22 thick at 40 mm, 24 double-thick at 80 mm. Geometry and field-frame transforms should be revalidated against authoritative input before detector sign-off.

## EDep-sim modifications

- Shared immutable field-grid cache in isolated FNAL worktree `/exp/dune/app/users/sushils/edep-sim-shared-bfield-cache`, commit `6f7b435`; source patch already on GitHub in [draft PR #3](https://github.com/sushil1739/DUNE-TMS-Magnetic-Field-Mapper/pull/3). Original base commit `0a6975949368dc50c4802f1511f4bbd52d5b7cf9`. Stored FNAL patch SHA256 `98f5cd4545463cba7522b8a7c228d6f8202eabdb730a75ff0737f958f7d7fd33`.
- Muon step-level diagnostic in isolated FNAL worktree `/exp/dune/app/users/sushils/edep-sim-field-diagnostic`, **local commit `97eab7f`**; source patch **is archived in this PR** at `edep_sim_patch/muon_field_diagnostic/EDEPSIM_MUON_FIELD_DIAGNOSTIC_97eab7f.patch`. Build `build-field-diagnostic/app/edep-sim`.
- For a valid event macro `/run/initialize` must execute before `/run/beamOn 1`. Initial run lacking initialization generated only a CSV header; subsequent runs completed correctly.
- Shared cache run completed 20 primary-muon events with one grid read and 319 grid reuses (~392 MiB resident memory as reported); original uncached run was interrupted at higher memory. These are not controlled equal-work performance measurements.

## Directly observed 40 kA primary-muon field exposure

One mu− at 5 GeV, start (500,-2202.23,11000) mm, +Z direction, seed 123456. Diagnostic measures each primary-muon **pre-step** field, assigned volume, material, and ds. Source result CSVs retained under:
`/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/`

| Metric | six-steel | parent volTMS |
|---|---:|---:|
| Output directory | `FIELD_AT_MUON_STEPS_40kA_SIXSTEEL_N1_V2/` | `FIELD_AT_MUON_STEPS_40kA_VOLTMS_N1_V1/` |
| Muon-step rows | 545 | 556 |
| Field-active steel rows | 230/230 | 240/240 |
| Nonzero-field non-steel rows | 0/315 | 302/316 |
| Steel pre-step sum(|B| ds) | 4.23701 T·m | 4.62354 T·m |
| Non-steel pre-step sum(|B| ds) | 0 | 5.38116 T·m |
| Total pre-step sum(|B| ds) | 4.23701 T·m | 10.00471 T·m |
| Signed sum(By ds) | −4.23137 T·m | −7.56137 T·m |
| Non-steel fraction of absolute exposure | 0% | 53.79% |

**Interpretation:** Six-steel assignment avoids exposing muons to the map in sampled air and scintillator positions. Parent volume assignment extends the map into sampled non-steel material. This is why the parent field *can* induce additional bending. Real fringe fields may be nonzero outside steel, so zero-gap is only a provisional engineering approximation, not a validated physical truth. These are different muon paths, not a matched-coordinate field comparison; pre-step sum(|B|ds) is not an exact Geant4 integrator result.

Previous 20-event trajectory check at global z=17.5 m: mean x (mm) zero field 525.51 (N20), parent 40 kA −1812.07 (N19), six-steel 40 kA −218.60 (N20). These runs did not all use precisely the same executable, and they do not constitute a controlled field-assignment test.

Full evidence [draft PR #4](https://github.com/sushil1739/DUNE-TMS-Magnetic-Field-Mapper/pull/4), `validation/40kA_muon_step_field_coverage_DEC2026.md`.

## Critical remaining work

1. **Archived:** exact `97eab7f` C++ diagnostic patch is included in this PR. Verify patch ancestry/compatibility with `6f7b435` before broader use; do not silently modify cache PR #3.
2. Verify fields at **identical spatial points** in two GDMLs: steel interior, both transverse and longitudinal gaps, scintillator, near boundaries, outside TMS. Include corresponding FEM support, if present.
3. Compare interpolated mapped B against trusted FEM/CSV/FLD samples in **consistent units and global coordinate frame**. Zero gap field is an assumption unless justified by FEM or geometry.
4. **Partially completed:** one-event 30/40/50 kA six-steel diagnostic runs are documented in `validation/30_40_50kA_sixsteel_muon_step_results_DEC2026.md`. Zero-field control, ensemble statistics, and controlled matched-path interpretation remain open.
5. Compare 30/40/50 kA **representative longitudinal B** consistently: estimate each plate's mean |B| (CSV path mean; FLD provisional element-volume estimate; mapper spatial volume estimate), then apply 400 mm sliding-window **steel-thickness-overlap** weighting; exclude air gaps. Never replace this with simple voxel average over empty space.
6. **SHA256 manifest completed:** see `handover/FINAL_ARTIFACT_SHA256_AND_BUILD_MANIFEST_DEC2026.md`. Canonical script inventory and environment reproducibility beyond recorded build metadata remain open. Never delete raw input or past working plots; archive unreviewed or duplicate scripts only after inventory.
7. Tracy to confirm model intended outside steel, authoritative geometry, field polarity, and acceptable physics tolerances.

## Suggested handover conclusion

Six-steel field assignment works as implemented and is a conservative provisional baseline where FEM field support in gaps is not established. The finite-V3 map and 30/40/50 kA physics response still require independent FEM comparisons, matched-point verification, reproducible simulation controls and physical interpretation of fringe fields.
