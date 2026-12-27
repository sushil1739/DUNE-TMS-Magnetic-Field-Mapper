# 40 kA Finite V3 — 6000-event validation

Date: 2026-12-26

## Configuration
- Finite V3 mapper referenced in six TMS steel logical volumes
- Fixed 5 GeV muon-gun configuration
- Three batches per charge, 1000 events per batch
- V2 six-hit local entrance fit and field-aware signed distance

## Results

| Metric | mu- | mu+ |
|---|---:|---:|
| Generated events | 3000 | 3000 |
| Reconstructed tracks | 2996 | 2989 |
| Correct sign | 2990 | 2984 |
| Incorrect sign | 6 | 5 |

Combined correct-sign fraction: 5974/5985 = 99.82%.

This is a fixed-kinematics correct-side fraction, not
a general DUNE-TMS charge-ID efficiency.

The validated V2 algorithm is already preserved in
the analysis directory. The 6000-event variant uses
the same algorithm with updated input/output paths.

See ../provenance/CHECKPOINT_6000.json for file hashes,
simulation seeds and actual Fermilab storage paths.

Outstanding: truth-independent sign audit, double-peak
investigation and wider kinematic validation.
