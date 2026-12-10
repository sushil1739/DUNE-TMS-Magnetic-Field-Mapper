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

This is the path referenced by the staged GDML. Confirm that the
file exists and matches the recorded checksum before using it.

An independently tested PNFS copy was also used in the
`TMS_V3_FIELD_LOADING_TEST` simulation campaign. Its path and
checksum must be reconciled with the staged GDML before handoff.

## File-integrity manifest

`manifests/40kA_data_dependencies.json`

This contains the sizes, locations and SHA-256 checksums of the
29 inventoried preserved/intermediate construction files.

External file paths may not be accessible outside the DUNE computing
environment. Contact the project maintainer for access.

## Storage policy

Large `.npy`, `.npz`, `.fld`, mapper ASCII and `.root` files are not
committed to this initial GitHub repository.
