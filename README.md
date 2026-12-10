# DUNE TMS Magnetic-Field Mapper

## Overview

This repository documents the construction and numerical validation of a
spatially varying magnetic-field map for the DUNE Near Detector Muon
Spectrometer (TMS).

The initial release focuses on the **40 kA-turn V3 finite-field
engineering candidate**, suitable for independent validation.

The field map provides Bx, By and Bz as functions of position and is
integrated with the TMS GDML geometry through Edep-sim's `ArbBField`.

**Status:** Numerical validation and one-event Edep-sim integration tests
completed. Independent physical-field and reconstruction validation are
pending.

## TMS geometry

The modeled detector contains 80 longitudinal steel layers:

| Region | Number of layers | Steel thickness |
|---|---:|---:|
| Thin | 34 | 15 mm |
| Thick | 22 | 40 mm |
| Double-thick | 24 | 80 mm |

Each layer contains four transverse steel blocks. The expected
transverse By polarity pattern is `+ - - +`.

## 40 kA V3 map

| Property | Value |
|---|---|
| Grid dimensions (X,Y,Z) | 77 x 51 x 1455 |
| Grid spacing | 100 x 100 x 5 mm |
| Total grid nodes | 5,713,785 |
| Field units | Tesla |
| Coordinate units | Millimeters |
| ASCII ordering | X slowest, Y middle, Z fastest |
| Field attachment | `volTMS` |

Mapper filename:

`Mapper_40kA_100_100_5_FINITE_V3.txt`

SHA-256:

`0983aaefc53461eb56cd1ea4c0f0dce361718f3ed62981bc65306362319288b3`

The full ASCII mapper is **not stored in GitHub** because it exceeds
GitHub's ordinary per-file size limit.

See `docs/DATA_LOCATIONS.md` for external file locations.

## Repository structure

- `scripts/`: Mapper construction, numerical tests, export and plotting.
- `validation/`: Numerical and geometry validation results.
- `plots/`: Existing diagnostic field visualizations.
- `gdml/`: TMS geometry configured with `ArbBField`.
- `backups/REFERENCE_CODE_AND_GEOMETRY/`: Preserved reference geometry
  and audit tools.
- `manifests/`: Mapper metadata and dependency checksums.
- `docs/`: Scientific methodology, integration and limitations.

## Construction process

The current V3 candidate is built from a preserved FEM-derived
GDML-global field dataset.

1. Classify missing field coverage against the steel geometry.
2. Audit interpolation support.
3. Construct V1 by recovering missing steel-field values.
4. Construct V2 by estimating longitudinal inter-plate gap fields.
5. Construct V3 using symmetry-constrained central-gap estimates.
6. Validate field values, provenance and interpolation.
7. Export the Edep-sim ASCII field map.
8. Attach the map to `volTMS` in GDML.

The staged scripts retain their original numbered names.

**Reproducibility boundary:** The repository documents and contains the
V1-to-V3 processing scripts, but large intermediate arrays and upstream
FEM preprocessing inputs remain external. It is not yet a fully
self-contained raw-FEM-to-final-map reproduction package.

## Validation

Completed evidence includes:

- Exact preservation of original supported FEM field vectors.
- Zero reported grid-node reproduction error.
- Finite field values in the numerical tests.
- 6,000 between-node interpolation samples with no nonfinite values
  and none exceeding 3 T.
- Expected four-column By polarity in tested plate positions.
- Successful Edep-sim loading and one-event muon/antimuon simulations.
- Source-code verification that the field manager attached to `volTMS`
  propagates to daughter logical volumes.

These results establish numerical and software-integration consistency,
not full physical accuracy.

See `docs/VALIDATION_RESULTS.md`.

## Requirements

The scripts use Python with NumPy, SciPy and Matplotlib.

A compatible Edep-sim and Geant4 installation is required only for
simulation-based integration testing.

## Known limitations

- Estimated field values are not independent FEM measurements.
- The 20 mm central transverse gap is smaller than the 100 mm X grid.
- Longitudinal gap and fringe-field estimates need physical validation.
- Zero-filled regions do not necessarily represent physically zero field.
- Reconstructed charge identification and momentum response have not
  been validated using this release.
- Coordinate-frame variants for collaborator handoff need separate
  confirmation.

## Project scope

This initial release contains the 40 kA V3 mapper methodology.
30 and 50 kA candidate development and three-current V3 comparisons
are future additions.

No ROOT event files are included.

## Collaborator handoff

See `docs/TRACY_HANDOFF.md`.
