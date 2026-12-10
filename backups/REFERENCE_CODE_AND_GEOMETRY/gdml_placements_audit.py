#!/usr/bin/env python3
"""Read-only audit of TMS GDML steel-block placements vs 80-plane mapper.

Use alongside audit_gdml_mapper_geometry_v2.py in the same scripts/ folder.
Does NOT certify magnetic-field coverage; does NOT change inputs.

Run from ~/CODES/TMS_BFIELD_DEC2026:
  ./.venv/bin/python scripts/audit_gdml_mapper_placements_v3.py
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import numpy as np

import audit_gdml_mapper_geometry_v2 as g2

TARGETS = [
    "nd_hall_with_lar_tms_nosand_CLEAN_NEW_GEOMETRY.gdml",
    "GDML_FIELD_BLOCK_REALIGNMENT/nd_hall_80layers_GDML_REALIGNED_DIAGNOSTIC.gdml",
]

def audit_gdml(path, mapper):
    gdml = g2.GDML(path)
    solids = {n: gdml.target_info(n) for n in g2.VOLUME_THICKNESS}
    physical_blocks = gdml.placements()
    grouped = defaultdict(list)
    for p in physical_blocks:
        z = round(float(p['center_mm'][2]), 5)
        grouped[z].append(p)
    plate_z = sorted(grouped)
    plates=[]
    for z in plate_z:
        ps=grouped[z]
        thick_set={g2.VOLUME_THICKNESS[p['logical']] for p in ps}
        if len(thick_set)!=1:
            raise ValueError(f'At Z={z}: mixed thicknesses {thick_set}')
        thick=next(iter(thick_set))
        boxes=[]
        for p in ps:
            dim=np.asarray(solids[p['logical']]['size_mm'],dtype=float)
            rot=np.asarray(p['R'],dtype=float)
            ext=np.abs(rot) @ (dim/2)
            cen=np.asarray(p['center_mm'],dtype=float)
            boxes.append({'logical':p['logical'],
                          'center_mm':[round(float(x),4) for x in cen],
                          'size_local_mm':[round(float(x),4) for x in dim],
                          'world_AABB_min_mm':[round(float(x),4) for x in cen-ext],
                          'world_AABB_max_mm':[round(float(x),4) for x in cen+ext],
                          'world_z_halfextent_mm':round(float(ext[2]),4),
                          'rotation_nonidentity':not np.allclose(rot,np.eye(3),atol=1e-9)})
        cz=np.mean([b['center_mm'][2] for b in boxes])
        zlow=min(b['world_AABB_min_mm'][2] for b in boxes)
        zhigh=max(b['world_AABB_max_mm'][2] for b in boxes)
        plates.append({'center_z_world_mm':round(float(cz),4),
                       'thickness_nominal_mm':thick, 'block_count':len(ps),
                       'unique_xy_centers':len({(round(p['center_mm'][0],4),round(p['center_mm'][1],4)) for p in ps}),
                       'world_z_lower_mm':zlow,'world_z_upper_mm':zhigh,
                       'blocks':boxes})
    # Separate distinct plate Zs from the number of transverse steel blocks.
    count_types=Counter(p['thickness_nominal_mm'] for p in plates)
    block_hist=Counter(p['block_count'] for p in plates)
    xy_hist=Counter(p['unique_xy_centers'] for p in plates)
    source=sorted(mapper,key=lambda x:x['center_mm'])
    gdml_plate=sorted(plates,key=lambda x:x['center_z_world_mm'])
    if len(source)!=len(gdml_plate):
        return {'name':path.name,'plates_total':len(gdml_plate),'blocks_total':len(physical_blocks),
                'plates_by_thickness':dict(count_types),'blocks_per_plate_histogram':dict(block_hist),
                'distinct_xy_centers_per_plate_histogram':dict(xy_hist),
                'issue':'Cannot compare Z arrays: unequal physical plate counts',
                'first_plate_blocks':gdml_plate[0]['blocks'] if gdml_plate else []}
    zs=np.array([p['center_z_world_mm'] for p in gdml_plate])
    zm=np.array([p['center_mm'] for p in source],float)
    gdml_thickness=[p['thickness_nominal_mm'] for p in gdml_plate]
    map_thickness=[int(p['thickness_mm']) for p in source]
    candidates=[]
    for direction in (1,-1):
        delta = zs - direction*zm
        offset=float(np.median(delta))
        residual=delta-offset
        candidates.append((float(np.max(np.abs(residual))),direction,offset,residual))
    err,direction,offset,residual=min(candidates,key=lambda c:c[0])
    # Count actual gaps between bounding surfaces, without assuming all are 50 mm.
    gaps=[]
    gap_mismatch=[]
    for i,(a,b) in enumerate(zip(gdml_plate,gdml_plate[1:])):
        gap=round(float(b['world_z_lower_mm']-a['world_z_upper_mm']),4)
        gaps.append(gap)
        if abs(gap-50)>0.05:
            gap_mismatch.append({'after_plate_1_based':i+1,'before_plate_1_based':i+2,
                                 'previous_region_mm':a['thickness_nominal_mm'],
                                 'next_region_mm':b['thickness_nominal_mm'],
                                 'actual_gap_mm':gap,
                                 'z_center_before_world_mm':a['center_z_world_mm'],
                                 'z_center_after_world_mm':b['center_z_world_mm']})
    # Inspect XY coordinates of all four blocks on representative 15,40,80-mm layers.
    representatives={}
    for thick in (15,40,80):
        sub=[p for p in gdml_plate if p['thickness_nominal_mm']==thick]
        if sub:
            representatives[str(thick)]=sub[0]
    drift_by_region={}
    for thick in (15,40,80):
        ix=[i for i,p in enumerate(source) if int(p['thickness_mm'])==thick]
        if ix:
            drift_by_region[str(thick)]={'max_abs_residual_mm':round(float(np.max(np.abs(residual[ix]))),6),
                                          'min_residual_mm':round(float(np.min(residual[ix])),6),
                                          'max_residual_mm':round(float(np.max(residual[ix])),6)}
    return {'name':path.name,'gdml_path':str(path),
            'plates_total':len(gdml_plate),'blocks_total':len(physical_blocks),
            'plates_by_thickness':{str(k):v for k,v in sorted(count_types.items())},
            'blocks_per_plate_histogram':{str(k):v for k,v in sorted(block_hist.items())},
            'distinct_xy_centers_per_plate_histogram':{str(k):v for k,v in sorted(xy_hist.items())},
            'thickness_sequence_matches_mapper':gdml_thickness==map_thickness,
            'source_to_world_z_direction':direction,
            'inferred_world_z_offset_mm_DIAGNOSTIC_ONLY':round(offset,6),
            'max_relative_z_residual_after_offset_mm':round(err,6),
            'z_residual_by_region_mm':drift_by_region,
            'gap_histogram_mm':dict(sorted(Counter(round(g,2) for g in gaps).items())),
            'gaps_not_50mm':gap_mismatch,
            'representative_world_placements':representatives,
            'first_gdml_z_center_mm':gdml_plate[0]['center_z_world_mm'],
            'last_gdml_z_center_mm':gdml_plate[-1]['center_z_world_mm'],
            'first_mapper_z_center_mm':float(zm[0]),
            'last_mapper_z_center_mm':float(zm[-1]),
            'untested':['XY coordinate frame alignment and exact steel boundaries',
                        'NaN field coverage inside true steel',
                        'Field-vector polarity, .fld source face continuity, edep-sim compatibility']}

def show(report):
    print(f"\n=== {report['name']} ===",flush=True)
    print('Physical Z layers:',report['plates_total'],'(target: 80)')
    print('Total transverse block placements:',report['blocks_total'],'(not automatically 160)')
    print('Thickness counts:',report['plates_by_thickness'])
    print('Blocks/layer histogram:',report['blocks_per_plate_histogram'])
    print('Distinct XY centers/layer histogram:',report['distinct_xy_centers_per_plate_histogram'])
    if 'issue' in report:
        print('STOP:',report['issue']);return
    print('Thickness sequence matches:',report['thickness_sequence_matches_mapper'])
    print('Z direction relative to mapper:',report['source_to_world_z_direction'])
    print('Estimated GLOBAL Z shift [mm]:',report['inferred_world_z_offset_mm_DIAGNOSTIC_ONLY'])
    print('Max plate-center residual AFTER removing one global shift [mm]:',
          report['max_relative_z_residual_after_offset_mm'])
    print('Residual by region:',report['z_residual_by_region_mm'])
    print('GDML gap histogram (mm):',report['gap_histogram_mm'])
    print('Non-50mm gaps:',len(report['gaps_not_50mm']))
    for r in report['gaps_not_50mm'][:12]:
        print(f"  After plate {r['after_plate_1_based']} ({r['previous_region_mm']}mm), "
              f"before plate {r['before_plate_1_based']} ({r['next_region_mm']}mm): "
              f"{r['actual_gap_mm']} mm")
    for thick, p in report['representative_world_placements'].items():
        print(f'\n  Example {thick}mm plate at world Z={p["center_z_world_mm"]} mm; blocks:')
        for b in p['blocks']:
            print(f'    {b["logical"]}: center {b["center_mm"]} mm, '
                  f'box dimensions {b["size_local_mm"]} mm, '
                  f'rotated={b["rotation_nonidentity"]}')
    print('COVERAGE: NOT CERTIFIED (requires validated global-to-local XYZ transform and steel mask)')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',type=Path,default=Path.home()/'CODES/TMS_BFIELD_DEC2026')
    ap.add_argument('--old',type=Path,default=Path.home()/'CODES/NEW_MAPPER_WITH__NEW_GEOMETRY')
    args=ap.parse_args()
    mapper=g2.source_plate_metadata(args.project)
    data=[]
    for relative in TARGETS:
        path=args.old/relative
        try:
            r=audit_gdml(path,mapper)
            data.append(r)
            show(r)
        except Exception as exc:
            print(f'BLOCKED for {relative}: {type(exc).__name__}: {exc}')
            data.append({'name':relative,'error':f'{type(exc).__name__}: {exc}'})
    out=args.project/'output/GDML_MAPPER_PLACEMENT_AUDIT_V3.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps({'gdml_audits':data,'read_only':True},indent=2)+'\n')
    print('\nSaved:',out)
    print('No GDML or mapper files modified.')

if __name__=='__main__':main()
