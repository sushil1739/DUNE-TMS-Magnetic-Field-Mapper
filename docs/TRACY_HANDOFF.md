# Handoff for independent TMS field validation

## Purpose

Provide the 40 kA V3 magnetic-field engineering candidate for
independent inspection of field magnitudes, polarity, spatial variation,
and consistency across thin, thick and double-thick TMS regions.

## Primary deliverables

- `Mapper_40kA_100_100_5_FINITE_V3.txt`
- GDML with `ArbBField` attached to `volTMS`
- Numerical validation reports
- Diagnostic field visualizations
- Checksums and construction provenance

The mapper is stored externally; see `DATA_LOCATIONS.md`.

## Initial checks for independent validation

1. Confirm mapper existence and SHA-256.
2. Verify the GDML field attachment and coordinate alignment.
3. Inspect Bx, By, Bz and |B| at representative steel positions.
4. Compare field variation across the 15, 40 and 80 mm regions.
5. Investigate field continuity through steel edges and air gaps.
6. Assess estimated/interpolated regions separately from original FEM
   supported points.

## Coordinate-frame warning

The current exported map uses GDML-global coordinates.
A source-frame or offset-free version must not be assumed identical
without applying and verifying the exact coordinate transformation.

A separately validated source-frame export remains pending.

## Physics-validation boundary

Reconstruction, signed-distance analysis and charge-identification
efficiency are future activities and are not prerequisites for this
initial mapper handoff.
