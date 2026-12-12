# Step 313: spatial separation in matched steel field bins

**Observation from FNAL analysis, 2026-12-11 CST.** Starting with 13 common 1 mm XYZ-rounded steel bins from primary-muon pre-step diagnostics at 30, 40 and 50 kA, the script chose the triplet with minimum maximum pairwise Euclidean distance within each bin. These are *not* all strictly identical points; all values are quoted at their respective sample locations.

| XYZ rounded bin (mm) | Maximum pairwise separation (mm) | 30 kA Bmag (T) | 40 kA Bmag (T) | 50 kA Bmag (T) |
|---|---:|---:|---:|---:|
| (491,-2206,11918) | 0.6745 | 1.30287 | 1.36001 | 1.49409 |
| (492,-2205,11855) | 0.5849 | 1.29677 | 1.37381 | 1.50538 |
| (492,-2205,11862) | 0.5960 | 1.29709 | 1.37358 | 1.50579 |
| (493,-2204,11788) | 0.4955 | 1.30914 | 1.38293 | 1.51357 |
| (495,-2203,11658) | 0.3245 | 1.32243 | 1.41884 | 1.53009 |
| (496,-2202,11592) | 0.2425 | 1.34077 | 1.42961 | 1.54398 |
| (498,-2202,11528) | 0.1702 | 1.35939 | 1.44738 | 1.55511 |
| (499,-2202,11398) | 0.0525 | 1.40045 | 1.50391 | 1.56886 |
| (499,-2202,11462) | 0.0989 | 1.37323 | 1.48247 | 1.56399 |
| (500,-2202,11202) | 0.0000 | 0.72131 | 0.74930 | 0.77939 |
| (500,-2202,11216) | 0.0010 | 1.44258 | 1.49372 | 1.55891 |
| (500,-2202,11268) | 0.0060 | 1.44972 | 1.51565 | 1.57623 |
| (500,-2202,11332) | 0.0242 | 1.42893 | 1.51800 | 1.57685 |

**Summary:** 13 bins common; maximum triplet separation 0.6745 mm; mean separation 0.2516 mm. All 13 show monotonically increasing Bmag from 30 to 40 to 50 kA. One matched bin reports 0.0000 mm separation to printed precision. Near steel boundaries even sub-mm coordinate variation can affect field; do not equate this with full fixed-coordinate validation or FEM-source agreement. Source CSV SHA256 hashes recorded in `validation/SHA256_MUON_FIELD_DIAGNOSTIC_OUTPUTS_DEC2026.txt`.

**Next:** fixed coordinate probe at representative locations across all plate classes and boundaries; compare against source FEM/CSV in same coordinate frame and units, and reproduce representative B longitudinal results with the agreed 400 mm steel-overlap weighting.
