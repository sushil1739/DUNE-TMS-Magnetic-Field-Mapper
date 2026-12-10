# 40 kA V3 validation results

## Numerical checks

The recorded validation includes:

- Original FEM-supported vectors preserved exactly.
- Maximum original-node reproduction error: 0.0 T.
- No nonfinite values in the 6,000 reported interpolation samples.
- No sampled interpolated field magnitude above 3 T.
- Maximum sampled interpolated magnitude approximately 2.385 T.
- Expected four-column By polarity checks across 80 layers.

Source reports:

- `validation/11_v3_numerical_audit.json`
- `validation/12_v3_cubic_interpolation_test.json`
- `validation/13_v3_gdml_manifest.json`

## Field provenance

The V3 grid contains directly supported FEM vectors and field
estimates created through steel recovery, longitudinal interpolation
and central symmetry.

These categories must not be treated as equally validated measurements.

## GDML and integration

The GDML attaches a single `ArbBField` to the `volTMS` logical volume.

The installed Edep-sim implementation uses:

`logVolume->SetFieldManager(manager, true);`

This enables field-manager propagation into daughter logical volumes.

The staged GDML manifest was written before the successful Edep-sim
simulation. Its original status remains preserved as historical
evidence; later integration success is documented here.

Successful one-event muon and antimuon simulation execution has been
observed using the V3 mapper.

## File integrity

The ASCII mapper matches its recorded SHA-256:

`0983aaefc53461eb56cd1ea4c0f0dce361718f3ed62981bc65306362319288b3`

Recorded file size: 367818448 bytes.

## What is NOT validated

- Physical accuracy of all estimated field regions.
- Fine-scale field variation across the 20 mm central gap.
- Comprehensive continuous-volume field-error bounds.
- Full reconstruction and signed-distance performance.
- Muon charge-identification efficiency with this map.
- Independent confirmation of all coordinate-frame exports.

The release is an engineering validation candidate, not a certified
physical field model.
