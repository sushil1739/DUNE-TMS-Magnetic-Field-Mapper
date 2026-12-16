#!/usr/bin/env python3
"""Create current-specific GDML candidates without changing geometry.

Only replaces the ArbBField auxvalue of volTMS.
This preserves the reference's field-attachment pattern;
it does not establish correct field propagation into steel.
"""
import os
from pathlib import Path
import xml.etree.ElementTree as ET
import hashlib

DATA = Path(os.environ.get("TMS_BFIELD_DATA_ROOT", str(Path.home() / "CODES/TMS_BFIELD_DEC2026"))).expanduser().resolve()
ROOT = DATA / "TMS_MAPPER_DEC09_UPDATED"
SOURCE = (
    ROOT / "backups/REFERENCE_CODE_AND_GEOMETRY/"
    "realigned_geometry.gdml"
)
OUT = ROOT / "output/GDML_FINITE_V3_CANDIDATES"

def sha256(data):
    return hashlib.sha256(data).hexdigest()

raw = SOURCE.read_bytes()
xml = ET.fromstring(raw)

matches = [
    aux
    for vol in xml.findall(".//volume")
    if vol.get("name") == "volTMS"
    for aux in vol.findall("auxiliary")
    if aux.get("auxtype") == "ArbBField"
]

if len(matches) != 1:
    raise RuntimeError(
        f"Expected one volTMS ArbBField; found {len(matches)}"
    )

old = matches[0].get("auxvalue")

if not old:
    raise RuntimeError("Empty existing field reference")

old_bytes = old.encode("utf-8")
if raw.count(old_bytes) != 1:
    raise RuntimeError(
        "Original mapper path must occur exactly once"
    )

plans = []

for current in (30, 50):
    folder = ROOT / "output" / (
        f"{current}kA_FINITE_FIELD_CANDIDATE_V3_CENTRAL_SYMMETRY"
    )

    mapper = folder / (
        f"Mapper_{current}kA_100_100_5_FINITE_V3.txt"
    )

    if not mapper.is_file():
        raise FileNotFoundError(mapper)

    destination = OUT / (
        f"realigned_geometry_{current}kA_FINITE_V3_CANDIDATE.gdml"
    )

    if destination.exists():
        raise FileExistsError(destination)

    updated = raw.replace(
        old_bytes,
        str(mapper.resolve()).encode("utf-8")
    )

    # Independently parse and check the modified XML.
    modified = ET.fromstring(updated)
    new_matches = [
        aux
        for vol in modified.findall(".//volume")
        if vol.get("name") == "volTMS"
        for aux in vol.findall("auxiliary")
        if aux.get("auxtype") == "ArbBField"
    ]

    if len(new_matches) != 1:
        raise RuntimeError("Field reference count changed")

    if new_matches[0].get("auxvalue") != str(mapper.resolve()):
        raise RuntimeError("Incorrect new mapper reference")

    restored = updated.replace(
        str(mapper.resolve()).encode("utf-8"),
        old_bytes
    )

    if restored != raw:
        raise RuntimeError(
            "Unexpected geometry or XML modification"
        )

    plans.append((current, destination, updated, mapper))

print("Source GDML SHA-256:", sha256(raw))
print("Source field reference:", old)
print("\nBoth current-specific candidates passed preflight.")

OUT.mkdir(parents=True, exist_ok=True)

for current, destination, updated, mapper in plans:
    with destination.open("xb") as f:
        f.write(updated)

    print(f"\n{current} kA GDML CREATED")
    print("GDML:", destination)
    print("Mapper:", mapper)
    print("GDML SHA-256:", sha256(updated))

print("\nOriginal geometry unchanged.")
print("Field inheritance and Edep-sim behavior NOT validated.")
