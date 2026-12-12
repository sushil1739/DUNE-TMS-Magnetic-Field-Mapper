# 30/40/50 kA six-steel muon-step field validation — observed preliminary results

**2026-12-11 CST (2026-12-12 UTC)**. Results copied from user-executed EDep-sim diagnostic terminal outputs on `dunegpvm06`. One 5 GeV primary mu− per current, start (500,−2202.23,11000) mm, +Z direction, random seed 123456, 6STEEL_ONLY GDMLs, EDep-sim diagnostic build from FNAL commit `97eab7f`. **Not a controlled common-path current comparison, final FEM validation or statistical measurement.**

| Current | Primary muon steps | Sampled steel steps | Sampled non-steel steps | Pre-step sum(|B| ds) inside steel (T·m) | Pre-step sum(|B| ds) outside steel (T·m) |
|---|---:|---:|---:|---:|---:|
| 30 kA | 629 | 219 | 410 | 4.28579 | 0 |
| 40 kA | 545 | 230 | 315 | 4.23701 | 0 |
| 50 kA | 622 | 228 | 394 | 4.86210 | 0 |

30 and 50 kA tests executed with the same isolated compiled EDep-sim diagnostic binary and separate 6STEEL_ONLY GDMLs, with explicit `/run/initialize`. User-provided output confirmed `PASS` for both, nonempty primary-muon CSVs, and zero non-steel `sum(|B| ds)`; assertion code also rejected nonzero non-steel samples above `1e-6 T`. 40 kA previously tested with the same binary using an equivalent explicit-initialization macro. Each test has a *different trajectory* and step partition, so the observed totals cannot be used to infer a monotonic field-vs-current relationship.

**FNAL output directories (raw outputs remain there):**
- `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_30kA_SIXSTEEL_N1_V1/`
- `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_40kA_SIXSTEEL_N1_V2/`
- `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_50kA_SIXSTEEL_N1_V1/`

Each has `MUON_FIELD_STEPS.csv`, initialized macro, ROOT output and run log. **Actual file hashes not yet collected.** Do not overwrite or delete previous outputs.

**Interpretation:** all three tested configurations return no field outside assigned steel at primary-muon sampled positions; this is correct for the chosen steel-only Geant4 assignment, not evidence that real fringe fields are absent.

**Important discrepancy:** 30 kA pre-step trajectory exposure (4.28579 T·m) exceeds 40 kA (4.23701 T·m). This is not necessarily a map or physics defect because path geometry and step length differ. Resolve by matched-coordinate `B(x,y,z)` comparison for all three current maps and, separately, by steel-overlap weighted 400 mm representative field curves.

**Next:** numerical FEM/map validation with coordinate transforms; compare equal global points including boundaries, actual simulated trajectories and a zero field control; archive diagnostic C++ patch SHA256 `e9c2f7783c02223a61ed52313b965073839df1fe7502baa8319e8d0c8f9be1b5` (FNAL patch 5,316 bytes, exact local commit `97eab7f121139caef3d80e9b1a81dfcccc896efb`). Patch currently FNAL-only pending actual transfer to GitHub.
