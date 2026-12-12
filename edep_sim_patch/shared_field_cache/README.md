# EDep-sim shared magnetic-field grid cache (experimental)

**Status:** Build and runtime tested on `dunegpvm06`; **not yet physics-equivalence validated**. This patch is for EDep-sim, not the magnetic-field mapper generator.

## Purpose

Avoid rereading and allocating the same large ASCII `ArbMagField` grid for each logical-volume field object. `EDepSimArbMagField.hh` and `.cc` use `std::shared_ptr<const FieldGrid>` with a process-local cache keyed by input filename. Each magnetic-field object retains its own pointer to shared immutable grid data; field ownership in the existing EDep-sim detector construction is unchanged.

## Provenance and preserved source

- Base EDep-sim checkout revision: `0a6975949368dc50c4802f1511f4bbd52d5b7cf9`.
- Patched EDep-sim checkout commit: `6f7b435` (local FNAL commit).
- Original patch path: `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/edep_sim_patch/EDEPSIM_SHARED_BFIELD_CACHE_V1.patch`.
- Patch SHA-256: `98f5cd4545463cba7522b8a7c228d6f8202eabdb730a75ff0737f958f7d7fd33`.
- Isolated source checkout: `/exp/dune/app/users/sushils/edep-sim-shared-bfield-cache/`.
- Build directory: `build-shared-cache/` in that checkout (not version controlled).

The exact patch file must be copied from the above archive; **do not reconstruct it from this README**.

## Reproduction

In a checkout of the *matching* base EDep-sim revision:

```bash
git apply --check EDEPSIM_SHARED_BFIELD_CACHE_V1.patch
git apply EDEPSIM_SHARED_BFIELD_CACHE_V1.patch
cmake -S . -B build-shared-cache
cmake --build build-shared-cache --parallel 2
```

The experimental build on FNAL needed `EDEPSIM_ROOT` set to the existing Spack-installed EDep-sim prefix so the default macro `lib/EDepSim/edepsim-defaults-1.0.mac` loaded. Check your local environment before running.

## Observed validation (2026-12-11)

40 kA, six-steel-only GDML, 5 GeV negative muons, seed 123456:

- 20/20 events completed; exit code 0.
- One ASCII field-map read; 319 cache-reuse messages.
- Peak resident memory: 401,124 KB (~392 MiB).
- Elapsed wall clock: 17.98 seconds.
- ROOT output: `/exp/dune/app/users/sushils/TMS_FINITE_V3_VALIDATION/6STEEL_CACHE_40kA_N20_VALIDATION_V1/muon_minus_5GeV_40kA_sixsteel_N20.root`.
- Initial unpatched six-steel run was interrupted during repeated map reads, with a reported 2,985,752 KB RSS (~2,916 MiB). These are **not controlled performance benchmarks**.

The same source had compiled successfully. A corrected-defaults one-event ROOT file also passed event, primary muon and geometry readability checks.

## Limitations / next qualification

1. Compare the patched and unpatched interpolated field values at representative and boundary coordinates under matching software conditions.
2. Check Geant4 field-manager inheritance and effective field along real muon paths, particularly air gaps and steel boundaries.
3. Compare identical-GDML simulations with equivalent run settings to isolate any code-version effects.
4. Assess memory, CPU, output size, and concurrency on larger samples before production use.
5. Cache key is the supplied filename string, not a content hash; changing file contents under the same filename during one process is unsupported.

**Do not equate successful cache reuse with physical correctness of the six-steel field assignment.** The parent-`volTMS` and six-steel-only configurations showed different bending and require an explicit physics review.
