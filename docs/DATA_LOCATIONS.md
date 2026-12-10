# Data locations and provenance

## Original working project (Mac)

`~/CODES/TMS_BFIELD_DEC2026/`

Original raw FEM sources:

`extracted/Data/40kA_fld/`

The corresponding 30 and 50 kA input sets are preserved separately.

## Preserved construction inputs

Relative to the original project:

`TMS_MAPPER_DEC09_UPDATED/backups/PRESERVED_40kA_V3_COMPLETE/`

Important source dataset:

`gdml_global_translated_candidate_v1/`

The construction pipeline requires its field, validity mask,
coordinates and metadata.

## Final 40 kA mapper (Mac)

`TMS_MAPPER_DEC09_UPDATED/output/40kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY/Mapper_40kA_100_100_5_FINITE_V3.txt`

## Final mapper (Fermilab PNFS)

`/pnfs/dune/persistent/users/sushils/TMS_BFIELD_DEC2026/TMS_MAPPER_DEC09_UPDATED/Mapper_40kA_100_100_5_FINITE_V3.txt`

Verified on Fermilab `dunegpvm06` on December 10, 2026:

- The GDML exists on PNFS.
- It contains exactly one `ArbBField` reference.
- The referenced field file exists.
- File size: `367818448` bytes.
- SHA-256: `0983aaefc53461eb56cd1ea4c0f0dce361718f3ed62981bc65306362319288b3`.
- The checksum matches the validated local 40 kA V3 export.

This verifies the published GDML reference and file identity.
It does not independently establish physical field accuracy.

## File-integrity manifest

`manifests/40kA_data_dependencies.json`

This contains the sizes, locations and SHA-256 checksums of the
29 inventoried preserved/intermediate construction files.

External file paths may not be accessible outside the DUNE computing
environment. Contact the project maintainer for access.

## Storage policy

Large `.npy`, `.npz`, `.fld`, mapper ASCII and `.root` files are not
committed to this initial GitHub repository.
