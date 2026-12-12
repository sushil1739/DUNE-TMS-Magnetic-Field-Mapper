# Approximate 30/40/50 kA matched-bin steel field comparison

**Source:** read-only diagnostic analysis of primary muon CSVs at FNAL, user-provided output, 2026-12-11 CST. The method groups `SteelTMS` pre-step coordinates by independently rounding x, y and z to the nearest integer millimetre. **Rounded-bin matching does not mean exactly equal coordinates.** No per-current coordinate offsets were printed yet; do not describe this as a fully controlled fixed-coordinate test.

Data paths:
- `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_30kA_SIXSTEEL_N1_V1/MUON_FIELD_STEPS.csv`
- `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_40kA_SIXSTEEL_N1_V2/MUON_FIELD_STEPS.csv`
- `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/FIELD_AT_MUON_STEPS_50kA_SIXSTEEL_N1_V1/MUON_FIELD_STEPS.csv`

Distinct rounded steel bins: 30 kA 214, 40 kA 220, 50 kA 224. Common rounded bins: **13**.

| Rounded (x,y,z) mm | 30 kA |B| T | 40 kA |B| T | 50 kA |B| T |
|---|---:|---:|---:|
| (491,-2206,11918) | 1.30287 | 1.36001 | 1.49409 |
| (492,-2205,11855) | 1.29677 | 1.37381 | 1.50538 |
| (492,-2205,11862) | 1.29709 | 1.37358 | 1.50579 |
| (493,-2204,11788) | 1.30914 | 1.38293 | 1.51357 |
| (495,-2203,11658) | 1.32243 | 1.41884 | 1.53009 |
| (496,-2202,11592) | 1.34077 | 1.42961 | 1.54398 |
| (498,-2202,11528) | 1.35939 | 1.44738 | 1.55511 |
| (499,-2202,11398) | 1.40045 | 1.50391 | 1.56886 |
| (499,-2202,11462) | 1.37323 | 1.48247 | 1.56399 |
| (500,-2202,11202) | 0.72131 | 0.74930 | 0.77939 |
| (500,-2202,11216) | 1.44258 | 1.49372 | 1.55891 |
| (500,-2202,11268) | 1.44972 | 1.51565 | 1.57623 |
| (500,-2202,11332) | 1.42893 | 1.51800 | 1.57685 |

All 13 bins show monotonically increasing |B| with 30 < 40 < 50 kA, with `By` negative for all three maps in the supplied output. This is encouraging evidence against an obvious current-ordering error *in these sampled regions*, not proof of monotonic ordering across all 80 plates or a validated FEM field.

**Open checks:** quantify pairwise XYZ separation inside each bin, run exact identical-coordinate queries for three maps, confirm absolute B values and coordinate transforms against original FEM/CSV/FLD sources and the 400-mm representative-field steel-overlap convention. Do not infer current ordering from path-integrated values sampled on different trajectories.
