#!/usr/bin/env python3
"""Read-only *candidate-coordinate* GDML/40kA mapper steel coverage audit.

Requires audit_gdml_mapper_geometry_v2.py and audit_gdml_mapper_placements_v3.py
in the same scripts/ directory, plus existing 40kA full 100x100x5 mm arrays.

IMPORTANT: The XY translation is INFERRED from the symmetry of the 4 steel
boxes. It is not proof of the field reader's local/global coordinate transform.
Shows both plate-index-aligned and one-global-Z-shift results. Preserves data.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np

import audit_gdml_mapper_geometry_v2 as g2
import audit_gdml_mapper_placements_v3 as v3

TOL = 1e-3  # mm: only count points strictly inside nominal GDML boxes


def block_xy_mask(X, Y, p, size, xoffset, yoffset):
    R = np.asarray(p['R'], dtype=float)
    if not np.allclose(R, np.eye(3), rtol=0, atol=1e-7):
        raise ValueError('Nonidentity rotated TMS block: this axis-aligned audit must not classify it')
    center = np.asarray(p['center_mm'], dtype=float)
    dim = np.asarray(size, dtype=float)
    return ((np.abs(X+xoffset-center[0]) < dim[0]/2 - TOL)
            & (np.abs(Y+yoffset-center[1]) < dim[1]/2 - TOL))


def check(path, source, x, y, z, plate_at_z, valid):
    gdml = g2.GDML(path)
    types = {n:gdml.target_info(n) for n in g2.VOLUME_THICKNESS}
    placements = gdml.placements()
    if gdml.issues:
        raise ValueError('GDML uses unsupported placement types: '+str(gdml.issues))
    groups = defaultdict(list)
    for p in placements:
        groups[round(float(p['center_mm'][2]),4)].append(p)
    layers = [groups[k] for k in sorted(groups)]
    if len(layers)!=80 or any(len(ps)!=4 for ps in layers):
        raise ValueError(f'Unexpected geometry: {len(layers)} layers, block multiplicities={[len(p) for p in layers][:10]}')
    source = sorted(source,key=lambda q:q['center_mm'])
    gm_z = np.array([float(layer[0]['center_mm'][2]) for layer in layers])
    src_z = np.array([float(m['center_mm']) for m in source])
    d = gm_z - src_z
    zshift=float(np.median(d))
    residual=d-zshift
    center_x=np.array([float(p['center_mm'][0]) for p in placements])
    center_y=np.array([float(p['center_mm'][1]) for p in placements])
    width_by_type={n:types[n]['size_mm'].tolist() for n in types}
    # Assumption: mapper transverse coordinates originate at geometric midpoint
    # of the symmetric four-block steel stack, not in world coordinates.
    xoffset=float((np.min(center_x)+np.max(center_x))/2)
    yoffset=float(np.median(center_y))
    X,Y=np.meshgrid(x,y)
    xy_masks=[]
    for ps in layers:
        block_masks=[block_xy_mask(X,Y,p,types[p['logical']]['size_mm'],xoffset,yoffset) for p in ps]
        layer_mask=np.logical_or.reduce(block_masks)
        overlapping=0
        summed=np.zeros(X.shape,dtype=np.uint8)
        for b in block_masks: summed+=b.astype(np.uint8)
        overlapping=int(np.count_nonzero(summed>1))
        if overlapping:
            raise ValueError(f'{overlapping} overlapping blocks on a single XY grid layer')
        xy_masks.append(layer_mask)

    def counts(zinds,xy):
        # returns physical box interiors at selected Z planes
        q=np.asarray(valid[zinds])[:,xy]
        n=int(q.size)
        return n,int(n-np.count_nonzero(q)),int(np.count_nonzero(q))

    per_plate=[]
    region={str(th):{'steel_grid_points':0,'missing_inside_steel':0,
                     'valid_inside_steel':0,'missing_at_Y_zero':0,
                     'missing_at_nonzero_Y':0,'steel_z_planes':0} for th in (15,40,80)}
    for i,(ps, m, xy) in enumerate(zip(layers,source,xy_masks)):
        thick=g2.VOLUME_THICKNESS[ps[0]['logical']]
        if any(g2.VOLUME_THICKNESS[p['logical']]!=thick for p in ps):
            raise ValueError('Mixed thicknesses in layer')
        if thick!=int(m['thickness_mm']):
            raise ValueError(f'Thickness mismatch at plate {i+1}')
        iz=np.flatnonzero(plate_at_z==int(m['index']))
        n,miss,good=counts(iz,xy)
        yzero=(np.abs(Y)<1e-8)&xy
        _,ymiss,_=counts(iz,yzero)
        rr=region[str(thick)]
        for key,value in [('steel_grid_points',n),('missing_inside_steel',miss),
                          ('valid_inside_steel',good),('missing_at_Y_zero',ymiss),
                          ('missing_at_nonzero_Y',miss-ymiss),('steel_z_planes',len(iz))]:
            rr[key]+=value
        per_plate.append({'plate_number':i+1,'thickness_mm':thick,
                          'mapper_center_z_mm':round(float(src_z[i]),4),
                          'gdml_center_z_world_mm':round(float(gm_z[i]),4),
                          'relative_z_residual_after_global_shift_mm':round(float(residual[i]),4),
                          'mapper_z_planes':int(len(iz)),
                          'gdml_xy_inside_points_per_plane':int(np.count_nonzero(xy)),
                          'gdml_xy_inside_total_over_mapper_plate_planes':n,
                          'nan_inside_candidate_steel':miss,
                          'missing_fraction':miss/n if n else None})
    for r in region.values():
        n=r['steel_grid_points']
        r['missing_fraction_inside_steel']=r['missing_inside_steel']/n if n else None

    # 3D test under ONE candidate XY translation and ONE global Z offset.
    # This does not hide the documented 5 and 10 mm region-specific offsets.
    current_mask=np.zeros(valid.shape,dtype=bool)
    for ps,xy in zip(layers,xy_masks):
        cen=float(ps[0]['center_mm'][2])
        thick=float(types[ps[0]['logical']]['size_mm'][2])
        iz=np.flatnonzero(np.abs(z+zshift-cen)<thick/2-TOL)
        current_mask[iz] |= xy
    n3d=int(np.count_nonzero(current_mask))
    missing3d=int(np.count_nonzero(current_mask & ~valid))
    missing3d_on_mapper_gaps=int(np.count_nonzero(current_mask & ~valid & (plate_at_z[:,None,None]<0)))
    valid_outside=int(np.count_nonzero(valid & ~current_mask))
    return {'gdml':str(path),'status':'CANDIDATE FRAME ONLY - NOT CERTIFIED',
            'physical_z_layers':len(layers),'transverse_blocks_total':len(placements),
            'xy_coordinate_assumption':{'x_world_mm':'x_mapper_mm + inferred_x_offset_mm',
                'y_world_mm':'y_mapper_mm + inferred_y_offset_mm',
                'inferred_x_offset_mm':xoffset,'inferred_y_offset_mm':yoffset,
                'not_verified_against_edep_sim_field_reader':True},
            'z_geometry':{'global_z_offset_from_plate_centers_mm':zshift,
                'maximum_plate_center_residual_after_one_offset_mm':float(np.max(np.abs(residual))),
                'region_residual_mm':{str(th): sorted({round(float(residual[i]),5) for i,m in enumerate(source) if int(m['thickness_mm'])==th}) for th in (15,40,80)}},
            'candidate_per_plate_alignment_coverage':{'counts_by_region':region,
                'total_grid_points':int(sum(p['gdml_xy_inside_total_over_mapper_plate_planes'] for p in per_plate)),
                'missing_inside':int(sum(p['nan_inside_candidate_steel'] for p in per_plate)),
                'per_plate':per_plate},
            'candidate_one_global_shift_3D_coverage':{
                'gdml_steel_grid_points':n3d,'nan_inside_gdml_steel':missing3d,
                'fraction_missing_inside_gdml_steel':missing3d/n3d if n3d else None,
                'nan_inside_gdml_steel_on_mapper_air_gap_planes':missing3d_on_mapper_gaps,
                'valid_mapper_points_outside_candidate_steel':valid_outside},
            'warning':'XY center inferred; GDML positions have 5/10 mm region drifts. No Geant4 geometry-navigation or field-interpolation certification.'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project',type=Path,default=Path.home()/'CODES/TMS_BFIELD_DEC2026')
    ap.add_argument('--old',type=Path,default=Path.home()/'CODES/NEW_MAPPER_WITH__NEW_GEOMETRY')
    args=ap.parse_args()
    root=args.project/'output/40kA/dualgrid_element_v1/mapper_100x100x5mm_v1/full_gdml_candidate'
    with np.load(root/'axes_mm.npz') as a:
        x,y,z,plate_at_z=(np.asarray(a[k]) for k in ('x_mm','y_mm','z_mm','plate_at_z'))
    valid=np.load(root/'valid.npy',mmap_mode='r')
    if valid.shape!=(len(z),len(y),len(x)):
        raise ValueError(f'Unexpected valid grid dimensions: {valid.shape}')
    mapper=g2.source_plate_metadata(args.project)
    results=[]
    for relative in v3.TARGETS:
        print('\n===',relative,'===',flush=True)
        try:
            r=check(args.old/relative,mapper,x,y,z,plate_at_z,valid)
            results.append(r)
            g=r['z_geometry']; print('Global Z offset:',g['global_z_offset_from_plate_centers_mm'],'mm; residual:',g['region_residual_mm'])
            print('Inferred candidate XY offsets [mm]:',r['xy_coordinate_assumption']['inferred_x_offset_mm'],r['xy_coordinate_assumption']['inferred_y_offset_mm'])
            print('Plate-aligned candidate coverage (using actual GDML XY box outlines):')
            for thick, s in r['candidate_per_plate_alignment_coverage']['counts_by_region'].items():
                print(f'  {thick} mm: steel grid points={s["steel_grid_points"]:,}; missing={s["missing_inside_steel"]:,}'
                      f' ({s["missing_fraction_inside_steel"]:.2%}); missing at Y=0={s["missing_at_Y_zero"]:,}')
            s=r['candidate_one_global_shift_3D_coverage']
            print(f'One-global-shift 3D: steel points={s["gdml_steel_grid_points"]:,}; missing inside={s["nan_inside_gdml_steel"]:,}'
                  f' ({s["fraction_missing_inside_gdml_steel"]:.2%}); missing on mapper gap planes={s["nan_inside_gdml_steel_on_mapper_air_gap_planes"]:,}')
            print('CANDIDATE classification only. XY transform and Z alignment not certified.')
        except Exception as ex:
            results.append({'gdml':relative,'status':'BLOCKED','error':f'{type(ex).__name__}: {ex}'})
            print('BLOCKED:',type(ex).__name__,str(ex),flush=True)
    out=args.project/'output/GDML_MAPPER_STEEL_COVERAGE_CANDIDATE_V4.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps({'read_only':True,'audits':results},indent=2)+'\n')
    print('\nSaved:',out,'\nNO maps or GDML modified.')

if __name__=='__main__':
    main()
