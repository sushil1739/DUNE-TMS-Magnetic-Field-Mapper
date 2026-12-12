# 40 kA finite-V3 muon-step magnetic-field coverage — preliminary validation

**Recorded:** 2026-12-11 (America/Chicago). **Status: preliminary, one primary muon per GDML.** This is a record of observed EDep-sim outputs, **not** a claim that the finite-V3 field is a physically validated DUNE-TMS field.

## Question

Does EDep-sim apply the 40 kA finite-V3 map at the muon's actual step positions within steel, and what changes when `ArbBField` is attached to the parent `volTMS` versus the six steel logical volumes?

Both GDMLs reference the same `Mapper_40kA_100_100_5_FINITE_V3.txt`. The six-steel version assigns the field to `thinvolTMS`, `thinvol2TMS`, `thickvolTMS`, `thickvol2TMS`, `doublevolTMS`, and `doublevol2TMS`; the parent version assigns it to `volTMS` only. EDep-sim uses `logVolume->SetFieldManager(manager, true)` for the field-bearing logical volume, propagating the assignment to daughters.

## Experimental setup

- FNAL host: `dunegpvm06`.
- Primary: one 5 GeV negative muon (`PDG=13`), starting at global coordinates `(500, -2202.23, 11000) mm` along `+Z`; random seed `123456`.
- Map grid: 77 × 51 × 1455, spacing 100 × 100 × 5 mm; 40 kA-turn finite-V3 candidate.
- EDep-sim base revision `0a6975949368dc50c4802f1511f4bbd52d5b7cf9`, shared-cache commit `6f7b435`.
- Experimental muon-step diagnostic commit **`97eab7f` in the local FNAL `diagnostic/field-at-muon-steps` worktree**. **This diagnostic source is not yet uploaded to this GitHub branch.**
- Diagnostic build: `/exp/dune/app/users/sushils/edep-sim-field-diagnostic/build-field-diagnostic/app/edep-sim`. Built with CMake `Debug`, GNU C++ 11.5, Geant4 10.6.1 from run log.
- Crucial command ordering: explicitly invoke `/run/initialize` before the macro's `/run/beamOn 1`. An earlier attempt lacked initialization, produced zero events and is retained as a failed diagnostic.
- The diagnostic records **primary muon pre-step position and time**, pre-step physical/logical volume, material, logical-volume manager (or global fallback), whether a detector field exists, Bx/By/Bz, `|B|`, and step length. It calls the registered Geant4 detector field's `GetFieldValue` at the pre-step global coordinates.

## Simulation outputs (retained on FNAL, not in Git)

**Six steel**
- Directory: `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_40kA_SIXSTEEL_N1_V2/`
- CSV: `MUON_FIELD_STEPS.csv` (545 data rows); `muon_minus_5GeV.root`, `edep_sim.log`, `muon_diagnostic_initialized.mac`.
- Log shows one event completed, map cache reuse, and primary muon step records.

**Parent volTMS**
- Directory: `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_40kA_VOLTMS_N1_V1/`
- CSV: `MUON_FIELD_STEPS.csv` (556 data rows), alongside ROOT file, log and macro.
- Log shows one event completed.

## Field coverage at recorded primary-muon pre-step positions

Treat `|B| > 1e-6 T` as a nonzero-field sample. `has_field` indicates a live detector-field object, not necessarily nonzero `|B|`.

| Measurement | Six steel | Parent volTMS |
|---|---:|---:|
| Sampled muon steps | 545 | 556 |
| Steps with nonzero `|B|` | 230 | 542 |
| Steel steps | 230 | 240 |
| Steel steps with nonzero `|B|` | 230 | 240 |
| Non-steel (air/scintillator) steps | 315 | 316 |
| Non-steel steps with nonzero `|B|` | 0 | 302 |
| Non-steel steps with zero `|B|` | 315 | 14 |

In the six-steel diagnostic all 230 sampled steel positions had a nonzero B field, while all 315 sampled non-steel positions had zero B. The steel samples observed `|B|` up to 1.518 T (thin), 1.289 T (thick), and 1.404 T (double-thick). The first nonzero samples had `By < 0` at global X ≈ 500 mm, consistent with the expected inner-column polarity in this trajectory.

In the parent-volume configuration the field manager also reached child air and scintillator volumes: **302/316 sampled non-steel steps had nonzero B**, with some values around 1.5 T. Three samples in outer `volDetEnclosure` air had no field.

This **confirms implemented assignment coverage along these sampled paths**. It does not certify the physical field in every TMS volume or at all boundaries.

## Approximate pre-step field exposure

For each step, compute `ds = step_length_mm/1000` and accumulate `sum(|B_pre| * ds)` and signed `sum(By_pre * ds)`. These are **pre-step numerical approximations**, not exact integrals along the curved trajectory or direct recordings of every Geant4 integration substep.

| Quantity | Six steel | Parent volTMS |
|---|---:|---:|
| Steel path length | 3.4246 m | 3.7259 m |
| Non-steel path length | 4.3706 m | 4.5438 m |
| Total path length | 7.7952 m | 8.2697 m |
| Steel `sum(|B|ds)` | 4.23701 T·m | 4.62354 T·m |
| Non-steel `sum(|B|ds)` | 0 T·m | 5.38116 T·m |
| Total `sum(|B|ds)` | 4.23701 T·m | 10.00471 T·m |
| Steel signed `sum(By ds)` | −4.23137 T·m | −3.04297 T·m |
| Non-steel signed `sum(By ds)` | 0 T·m | −4.51840 T·m |
| Total signed `sum(By ds)` | −4.23137 T·m | −7.56137 T·m |
| Fraction of absolute exposure outside steel | 0.00% | 53.79% |

Parent-volume absolute field exposure was approximately **2.36×** the six-steel exposure **along these separate simulated trajectories**. The extra non-steel exposure offers a concrete explanation for part of the stronger parent-volume bending, but the two particle trajectories differ in path length, steel occupancy, field direction, and momentum evolution. Do **not** treat this as a controlled common-path field integral or claim a linear relation between `sum(|B|ds)` and displacement.

Related previous 20-event comparison at global Z=17.5 m:
- 0 T: mean X=525.51 mm (20 events).
- 40 kA parent volTMS: mean X=−1812.07 mm (19 events reached).
- 40 kA six-steel: mean X=−218.60 mm (20 events).
These earlier simulations did not all use the exact same executable; an equal-build control is still required.

## Scientific interpretation and limitations

**Observed:** Restricting the field to the six steel logical volumes prevents this simulation configuration from assigning a mapped field to the sampled non-steel volumes. Parent `volTMS` exposes air/scintillator to significant mapped fields.

**Provisional engineering recommendation:** Use six-steel-only as the conservative baseline **if the map is justified only within steel**, and retain parent-volume as a sensitivity/comparison configuration. Do not call the parent-volume map necessarily incorrect or six-steel physically exact without independent measurements or validated FEM fringe fields.

**Physics caveat:** Real magnetized steel has fringe fields beyond steel boundaries. Artificially zeroing air gaps may underestimate real bending, while extending a steel-derived map to all non-steel regions may overestimate it. A valid model must address field support, boundaries, the FEM data coverage and the intended detector magnetic circuit.

**Known diagnostic limitations:**
1. One muon per configuration; trajectories differ, so sampled positions are not matched.
2. Step-start samples only, not actual every-substep integration values; boundary crossing requires pre/post and/or controlled point queries.
3. Boolean `has_field` is not proof of nonzero magnetic field.
4. The current local diagnostic creates its CSV with truncation; protect existing results using unique output directories.
5. The shared-field caching patch has not passed a controlled numerical-equivalence test against unpatched interpolation.
6. The 30/40/50 kA representative field comparison must use the **same 400 mm longitudinal steel-thickness-overlap weighting** (air excluded), with separately documented per-plate `|B|` estimators.
7. The diagnostic source revision `97eab7f` is preserved in local FNAL Git but **not yet in this public mapper repository**. The tested cache patch, separately, is archived in GitHub draft PR #3.

## Next tests and collaborator handover

1. Archive the diagnostic source as a source patch with exact base commit and checksum, and upload to GitHub in a separate reviewed change.
2. Test the effective field at **matched global coordinates** in steel, longitudinal air gaps, transverse gap, scintillator, field boundaries, and outside detector. Identify physical volume, material, field manager and returned B vector.
3. Repeat the 40 kA parent-volume and six-steel events with identical diagnostic EDep-sim builds and seeds, then check non-steel field exposure and bending.
4. Validate the actual numerical interpolator against the unmodified EDep-sim implementation.
5. Complete per-current 30/40/50 kA six-steel comparisons, preserving 0 T control.
6. Record file inventory, SHA256 checksums, reproducible commands, map-provenance limits and outstanding caveats for Tracy.

**Review request for Tracy:** Which field locations (steel only versus steel plus FEM-validated fringe regions) are the intended physics model, and which FEM data, if any, support non-steel regions?
