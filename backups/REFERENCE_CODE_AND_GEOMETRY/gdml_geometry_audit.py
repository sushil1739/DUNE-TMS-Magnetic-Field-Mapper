#!/usr/bin/env python3
"""Read-only TMS GDML <-> December-2026 field-map audit.

Checks six TMS steel logical volumes, physical placements, Z alignment,
field coverage on the 40-kA *full* 100x100x5-mm grid, and representative
source-FLD face discontinuities. Does not modify input or mapper files.

Requires project's venv with numpy; standard Python for XML and report writing.
Run from ~/CODES/TMS_BFIELD_DEC2026:
    ./.venv/bin/python scripts/audit_gdml_mapper_geometry_v2.py

This auditor supports ordinary box solids and direct/nested physvol placements.
It refuses to certify unsupported solids, rotations, unexpanded replication,
unknown GDML expression units, or coordinate-frame mismatches.
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

EXPECTED = {15: 34, 40: 22, 80: 24}
VOLUME_THICKNESS = {
    "thinvolTMS": 15, "thinvol2TMS": 15,
    "thickvolTMS": 40, "thickvol2TMS": 40,
    "doublevolTMS": 80, "doublevol2TMS": 80,
}
LENGTH = {"mm": 1., "millimeter": 1., "cm": 10., "centimeter": 10.,
          "m": 1000., "meter": 1000., "um": .001, "micrometer": .001}
# GDML uses "degree" and "radian" as well as the common short forms.
ANGLE = {"deg": math.pi/180, "degree": math.pi/180,
         "rad": 1., "radian": 1.,
         "mrad": .001, "milliradian": .001}
VERTEX = (0, 4, 7, 9)
FACE_INDEX = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))


def local(e):
    return e.tag.rsplit('}', 1)[-1]


def direct(e, name):
    return next((c for c in e if local(c) == name), None)


def number_expression(expr, names):
    """GDML numerics without eval(). Reject unknown function/variable."""
    funcs = {"sqrt": math.sqrt, "sin": math.sin, "cos": math.cos, "tan": math.tan,
             "asin": math.asin, "acos": math.acos, "atan": math.atan, "abs": abs}
    ops = {ast.Add: lambda a,b: a+b, ast.Sub: lambda a,b: a-b,
           ast.Mult: lambda a,b: a*b, ast.Div: lambda a,b: a/b,
           ast.Pow: lambda a,b: a**b}
    def walk(node):
        if isinstance(node, ast.Expression): return walk(node.body)
        if isinstance(node, ast.Constant) and type(node.value) in (int, float): return float(node.value)
        if isinstance(node, ast.Name) and node.id in names: return float(names[node.id])
        if isinstance(node, ast.BinOp) and type(node.op) in ops: return ops[type(node.op)](walk(node.left), walk(node.right))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub): return -walk(node.operand)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.UAdd): return walk(node.operand)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in funcs and len(node.args)==1:
            return funcs[node.func.id](walk(node.args[0]))
        raise ValueError(f'Unsupported expression: {expr}')
    return walk(ast.parse(str(expr), mode='eval'))


class GDML:
    def __init__(self, path):
        self.path = Path(path)
        root = ET.parse(path).getroot()
        self.root = root
        self.names = {"pi": math.pi, "twopi": 2*math.pi}
        define = next((e for e in root if local(e) == 'define'), None)
        self.positions, self.rotations = {}, {}
        if define is not None:
            for v in define:
                if local(v) in ('constant', 'variable', 'quantity', 'expression') and v.get('name'):
                    try:
                        value = v.get('value') or (v.text or '').strip()
                        unit = v.get('unit')
                        factor = LENGTH.get(unit, ANGLE.get(unit, 1.))
                        self.names[v.get('name')] = number_expression(value, self.names)*factor
                    except (ValueError, SyntaxError):
                        pass
            for v in define:
                if local(v) == 'position' and v.get('name'): self.positions[v.get('name')] = v
                if local(v) == 'rotation' and v.get('name'): self.rotations[v.get('name')] = v
        self.volumes = {e.get('name'): e for e in root.iter() if local(e) in ('volume','assembly') and e.get('name')}
        self.solids = {e.get('name'): e for e in root.iter() if local(e) in ('box','trd','tube','trap','polycone','subtraction','union','intersection','eltube','xtru') and e.get('name')}
        setup = next((e for e in root if local(e) == 'setup'), None)
        world = direct(setup, 'world') if setup is not None else None
        self.world = world.get('ref') if world is not None else None
        self.issues = []

    def num(self, value):
        return number_expression(value, self.names)

    def vector(self, element, kind):
        units = LENGTH if kind == 'position' else ANGLE
        default = 'mm' if kind == 'position' else 'deg'
        unit = element.get('unit', default)
        if unit not in units: raise ValueError(f'Unsupported {kind} unit: {unit}')
        return np.array([self.num(element.get(k, '0')) * units[unit] for k in 'xyz'])

    def phys_transform(self, phys):
        p = direct(phys, 'position')
        pref = direct(phys, 'positionref')
        if p is None and pref is not None: p = self.positions.get(pref.get('ref'))
        if pref is not None and p is None: raise ValueError(f"Unknown positionref {pref.get('ref')}")
        r = direct(phys, 'rotation')
        rref = direct(phys, 'rotationref')
        if r is None and rref is not None: r = self.rotations.get(rref.get('ref'))
        if rref is not None and r is None: raise ValueError(f"Unknown rotationref {rref.get('ref')}")
        xyz = self.vector(p, 'position') if p is not None else np.zeros(3)
        angles = self.vector(r, 'rotation') if r is not None else np.zeros(3)
        ax,ay,az = angles
        cx,sx,cy,sy,cz,sz = math.cos(ax),math.sin(ax),math.cos(ay),math.sin(ay),math.cos(az),math.sin(az)
        rx=np.array([[1,0,0],[0,cx,-sx],[0,sx,cx]])
        ry=np.array([[cy,0,sy],[0,1,0],[-sy,0,cy]])
        rz=np.array([[cz,-sz,0],[sz,cz,0],[0,0,1]])
        return xyz, rz@ry@rx, bool(np.any(np.abs(angles)>1e-10))

    def target_info(self, name):
        v=self.volumes.get(name)
        if v is None: raise ValueError(f'Missing TMS volume {name}')
        m=direct(v, 'materialref'); sr=direct(v, 'solidref')
        mat=m.get('ref') if m is not None else None
        solidname=sr.get('ref') if sr is not None else None
        s=self.solids.get(solidname)
        if s is None or local(s) != 'box':
            raise ValueError(f'{name}: non-box/unknown solid {solidname}; needs geometric navigation')
        unit=s.get('lunit','mm')
        if unit not in LENGTH: raise ValueError(f'{name}: unknown box length unit {unit}')
        dims=np.array([self.num(s.get(k))*LENGTH[unit] for k in 'xyz'])
        if np.any(dims <= 0): raise ValueError(f'{name}: invalid box dimensions')
        aux=[]
        for a in v:
            if local(a)=='auxiliary' and 'field' in a.get('auxtype','').lower():
                aux.append({'type':a.get('auxtype',''), 'value':a.get('auxvalue','')})
        return {'name':name,'material':mat,'solid':solidname,'size_mm':dims,'fields':aux}

    def placements(self):
        if self.world not in self.volumes:
            raise ValueError('GDML <setup><world ref=...> not found in structure')
        children={name:[p for p in v if local(p)=='physvol'] for name,v in self.volumes.items()}
        deps={name:[(direct(p,'volumeref') if direct(p,'volumeref') is not None else direct(p,'assemblyref')) for p in phys]
              for name, phys in children.items()}
        targets=set(VOLUME_THICKNESS)
        def can_reach(name, stack=frozenset()):
            if name in targets: return True
            if name in stack: return False
            return any(d is not None and can_reach(d.get('ref'),stack|{name}) for d in deps.get(name,()))
        out=[]
        def visit(name, rotation, position, depth=0):
            if depth > 80: raise ValueError('GDML nesting too deep')
            parent=self.volumes.get(name)
            if parent is None: return
            for p in children.get(name,()):
                dr=direct(p,'volumeref')
                if dr is None: dr=direct(p,'assemblyref')
                if dr is None: continue
                dest=dr.get('ref')
                if not can_reach(dest): continue
                t,r,rotated=self.phys_transform(p)
                R=rotation@r
                xyz=position + rotation@t
                if dest in targets:
                    out.append({'logical':dest,'center_mm':xyz,'R':R,'rotated':not np.allclose(R,np.eye(3),atol=1e-9),
                                'path':f"{name}/{p.get('name') or dest}"})
                else: visit(dest,R,xyz,depth+1)
        visit(self.world,np.eye(3),np.zeros(3))
        # Note, unsupported replication/parameterisation on a branch can invalidate counts.
        relevant={name for name in self.volumes if can_reach(name)}
        for name in relevant:
            for e in self.volumes[name]:
                if local(e) in ('replicavol','paramvol','divisionvol','file'):
                    self.issues.append(f'{name}: unsupported placement type {local(e)}')
        return out


def source_plate_metadata(project):
    p=project/'output/40kA/dualgrid_element_v1/mapper_100x100x5mm_v1/metadata.json'
    if not p.exists(): raise FileNotFoundError(f'Mapper plate metadata not found: {p}')
    data=json.loads(p.read_text())
    records=data.get('plates',[])
    if len(records)!=80: raise ValueError(f'Expected 80 mapper plate records, found {len(records)}')
    return records


def analyze_placements(project, path):
    gdml=GDML(path)
    kinds={name:gdml.target_info(name) for name in VOLUME_THICKNESS}
    placements=gdml.placements()
    mapper=source_plate_metadata(project)
    report={'gdml':str(path), 'world':gdml.world, 'logical_volumes':[], 'placement_count':len(placements),
            'counts_by_thickness':{},'issues':list(gdml.issues)}
    for name,info in kinds.items():
        report['logical_volumes'].append({'name':name,'material':info['material'],'solid':info['solid'],
                      'size_mm':info['size_mm'].tolist(),'fields':info['fields'],
                      'placements':sum(p['logical']==name for p in placements)})
        if 'steel' not in (info['material'] or '').lower():
            report['issues'].append(f'{name}: material is not named steel: {info["material"]}')
        if abs(info['size_mm'][2]-VOLUME_THICKNESS[name])>.05:
            report['issues'].append(f'{name}: box thickness is {info["size_mm"][2]:g} mm, expected {VOLUME_THICKNESS[name]}')
    sorted_plates=[]
    by_thick=defaultdict(list)
    for p in placements:
        p['thickness_mm']=VOLUME_THICKNESS[p['logical']]
        p['size_mm']=kinds[p['logical']]['size_mm']
        by_thick[p['thickness_mm']].append(p)
    for thickness, count in EXPECTED.items():
        sub=by_thick[thickness]
        groups=defaultdict(list)
        for p in sub:
            key=round(p['center_mm'][2],3)
            groups[key].append(p)
        report['counts_by_thickness'][str(thickness)]={'half_placements':len(sub),'distinct_z_positions':len(groups),
                                                         'half_placements_per_z':dict(Counter(len(v) for v in groups.values()))}
        if len(sub)!=2*count: report['issues'].append(f'{thickness}mm: expected {2*count} half-placements, got {len(sub)}')
        if len(groups)!=count: report['issues'].append(f'{thickness}mm: expected {count} Z positions, got {len(groups)}')
        for z,ps in groups.items():
            if len(ps)!=2: report['issues'].append(f'{thickness}mm: Z={z} mm has {len(ps)} halves instead of 2')
            sorted_plates.append({'z_mm':z,'thickness_mm':thickness, 'halves':len(ps)})
    sorted_plates.sort(key=lambda v:v['z_mm'])
    report['distinct_z_total']=len(sorted_plates)
    if len(sorted_plates)!=80: report['issues'].append(f'Expected 80 physical Z plate positions, got {len(sorted_plates)}')
    sorted_expected=sorted(mapper,key=lambda v:v['center_mm'])
    if len(sorted_plates)==80:
        worst=float('nan'); z_delta=[]; wrong_types=0
        for m,g in zip(sorted_expected,sorted_plates):
            z_delta.append(g['z_mm']-m['center_mm'])
            wrong_types+=int(m['thickness_mm']!=g['thickness_mm'])
        worst=max(abs(v) for v in z_delta)
        report['source_vs_gdml']={'max_abs_z_difference_mm':worst, 'mean_z_offset_mm':float(np.mean(z_delta)),
                                  'max_residual_after_constant_offset_mm':float(np.max(abs(np.asarray(z_delta)-np.median(z_delta)))),
                                  'wrong_thickness_order':wrong_types,
                                  'first_gdml_z_center_mm':sorted_plates[0]['z_mm'],
                                  'last_gdml_z_center_mm':sorted_plates[-1]['z_mm']}
        if worst>.1: report['issues'].append(f'GDML Z placement differs from mapper by up to {worst:.3f}mm; DO NOT infer local coordinates automatically')
        if wrong_types: report['issues'].append(f'{wrong_types} mismatched plate thicknesses by Z order')
        gaps=[b['z_mm']-b['thickness_mm']/2-(a['z_mm']+a['thickness_mm']/2) for a,b in zip(sorted_plates,sorted_plates[1:])]
        report['gdml_gaps_mm']={'number':len(gaps), 'min':min(gaps),'max':max(gaps),
                                 'max_abs_error_from_50':max(abs(g-50) for g in gaps)}
        if max(abs(g-50) for g in gaps)>.1: report['issues'].append('GDML physical gaps are not all 50 mm')
    report['axis_aligned']=all(not p['rotated'] for p in placements)
    if not report['axis_aligned']: report['issues'].append('Nontrivial placement rotation: field coverage not evaluated by this box-only audit')
    return report,gdml,placements,kinds,sorted_plates


def field_coverage(project, report, gdml, placements, kinds):
    if report['issues'] or len(placements)!=160 or not report['axis_aligned']:
        return {'status':'SKIPPED — geometric count/Z/rotation/units issues prevent trusted coverage classification'}
    root=project/'output/40kA/dualgrid_element_v1/mapper_100x100x5mm_v1/full_gdml_candidate'
    axes=np.load(root/'axes_mm.npz')
    x,y,z=[axes[k] for k in ('x_mm','y_mm','z_mm')]
    valid=np.load(root/'valid.npy',mmap_mode='r')
    B=np.load(root/'B_xyz_T.npy',mmap_mode='r')
    if valid.shape != (len(z),len(y),len(x)):
        raise ValueError(f'Grid shape mismatch {valid.shape} vs axes {(len(z),len(y),len(x))}')
    X,Y=np.meshgrid(x,y)
    steel=np.zeros(valid.shape,dtype=bool)
    polarity_stats=[]
    # Include nominal box interiors, excluding a 0.001 mm boundary layer.
    for p in placements:
        cx,cy,cz=p['center_mm']; hx,hy,hz=p['size_mm']/2
        zz=np.flatnonzero(abs(z-cz)<hz-0.001)
        xy=(abs(X-cx)<hx-0.001) & (abs(Y-cy)<hy-0.001)
        if not xy.any() or not len(zz):
            report['issues'].append(f'{p["logical"]} at Z={cz:g} has no sampled in-box XY or Z nodes')
            continue
        steel[zz] |= xy
        gdml_uniform=[]
        for field in kinds[p['logical']]['fields']:
            if field['type'].lower() not in ('bfield','magneticfield'): continue
            tokens=re.findall(r'(?<![A-Za-z])[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?',field['value'])
            if len(tokens)==3:
                gdml_uniform.append([float(t) for t in tokens])
        if gdml_uniform and gdml_uniform[0][1] != 0:
            positive=gdml_uniform[0][1]>0
            count=0; match=0
            for k in zz:
                mask=xy & valid[k]
                count+=int(mask.sum())
                match+=int(((B[k,:,:,1][mask]>0)==positive).sum())
            polarity_stats.append({'logical':p['logical'],'z_mm':float(cz),'gdml_expected_By_sign':('+' if positive else '-'),
                                   'mapper_sample_count':count,'sign_match_fraction':(match/count if count else None)})
    valid_bool=np.asarray(valid)
    inside_total=int(steel.sum())
    inside_missing=int(np.count_nonzero(steel & ~valid_bool))
    outside_valid=int(np.count_nonzero(~steel & valid_bool))
    by_region={}
    mapper_plates=source_plate_metadata(project)
    plate_at_z=axes['plate_at_z']
    for thick in EXPECTED:
        idx=[p['index'] for p in mapper_plates if p['thickness_mm']==thick]
        z_indices=np.flatnonzero(np.isin(plate_at_z,idx))
        tmp=steel[z_indices]
        vv=valid_bool[z_indices]
        by_region[f'R{list(EXPECTED).index(thick)+1}_{thick}mm']={
            'gdml_inside_grid_points':int(tmp.sum()),
            'missing_inside_steel':int(np.count_nonzero(tmp & ~vv)),
            'valid_outside_gdml_steel':int(np.count_nonzero(~tmp & vv))}
    return {'status':'EVALUATED axis-aligned box solids, original GDML and mapper coordinates',
            'gdml_steel_grid_points':inside_total,
            'missing_inside_gdml_steel':inside_missing,
            'missing_inside_gdml_steel_fraction':inside_missing/inside_total if inside_total else None,
            'valid_mapper_points_outside_gdml_steel':outside_valid,
            'regions':by_region, 'polarity_comparisons':polarity_stats,
            'limits':'Box material mask only; actual CSG/overlap navigator and global-frame field semantics need Geant4 validation'}


def fld_face_continuity(path):
    """Find pairs of tetrahedral faces sharing exactly the same coordinates."""
    with path.open() as f:
        line=f.readline()
        second=f.readline().split()
        if not line.startswith('Vector data') or len(second)!=2 or second[0]!='NumElems':
            raise ValueError(f'Unexpected header: {path}')
        n=int(second[1]); raw=np.loadtxt(f)
    if raw.shape!=(10*n,6): raise ValueError(f'Unexpected FLD shape: {path}')
    d=raw.reshape(n,10,6)[:,VERTEX]
    xyz=d[:,:,:3]; bv=d[:,:,3:]
    faces=defaultdict(list)
    div=[]
    for i in range(n):
        pos=xyz[i]; Bv=bv[i]
        J=np.column_stack((pos[1]-pos[0],pos[2]-pos[0],pos[3]-pos[0]))
        if abs(np.linalg.det(J))>1e-15:
            gradient=(Bv[1:]-Bv[0]).T@np.linalg.inv(J)
            div.append(float(np.trace(gradient)))
        for corners in FACE_INDEX:
            triangle=pos[list(corners)]
            key=tuple(sorted(tuple(np.round(p*1e6).astype(np.int64)) for p in triangle))
            normal=np.cross(triangle[1]-triangle[0],triangle[2]-triangle[0])
            area=np.linalg.norm(normal)
            if area:
                faces[key].append((Bv[list(corners)].mean(axis=0),normal/area))
    jumps=[]; normal_jumps=[]
    for records in faces.values():
        if len(records)==2:
            (b1,norm),(b2,_)=records
            diff=b1-b2
            jumps.append(float(np.linalg.norm(diff)))
            normal_jumps.append(float(abs(diff@norm)))
    return {'file':path.name,'tetrahedra':n,'shared_faces':len(jumps),
            'jump_over_0p1T_fraction':float(np.mean(np.array(jumps)>.1)) if jumps else None,
            'max_vector_jump_T':max(jumps) if jumps else None,
            'max_normal_jump_T':max(normal_jumps) if normal_jumps else None,
            'volume_unweighted_div_rms_T_per_m':float(np.sqrt(np.mean(np.square(div)))) if div else None,
            'note':'Element-wise reconstructed B, not evidence that original FEM solver itself is wrong'}


def summarize_one(project,path):
    print(f'\n=== GDML: {path.name} ===',flush=True)
    report, gdml, placements,kinds,plates=analyze_placements(project,path)
    print('Six TMS logical volumes:',len(report['logical_volumes']))
    print('TMS steel half placements:', report['placement_count'],'(expect 160)')
    for thick,rec in report['counts_by_thickness'].items():
        print(f'  {thick}mm: {rec["half_placements"]} halves, {rec["distinct_z_positions"]} Z positions')
    print('Distinct physical plate positions:',report['distinct_z_total'],'(expect 80)')
    if 'source_vs_gdml' in report:
        print('Max GDML-source plate-center difference:', f'{report["source_vs_gdml"]["max_abs_z_difference_mm"]:.3f} mm')
    if 'gdml_gaps_mm' in report:
        print('GDML gap range [mm]:',report['gdml_gaps_mm']['min'],report['gdml_gaps_mm']['max'])
    if report['issues']:
        for i in report['issues'][:10]: print('  CHECK:',i)
    report['coverage']=field_coverage(project,report,gdml,placements,kinds)
    c=report['coverage']
    print('Coverage:',c['status'])
    if c['status'].startswith('EVALUATED'):
        print('  GDML steel sample nodes:',c['gdml_steel_grid_points'])
        print('  NaN inside GDML steel:',c['missing_inside_gdml_steel'],
              f'({100*c["missing_inside_gdml_steel_fraction"]:.2f}%)')
        print('  Valid field outside GDML steel:',c['valid_mapper_points_outside_gdml_steel'])
        for region,stats in c['regions'].items():
            print(' ',region,stats)
        if c['polarity_comparisons']:
            good=[p for p in c['polarity_comparisons'] if p['sign_match_fraction'] is not None]
            if good:
                print('  GDML uniform-field aux vs map By sign: minimum per-half match fraction',
                      f'{min(p["sign_match_fraction"] for p in good):.3%}')
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    project_default=Path.home()/'CODES/TMS_BFIELD_DEC2026'
    parser.add_argument('--project',type=Path,default=project_default)
    parser.add_argument('--old',type=Path,default=Path.home()/'CODES/NEW_MAPPER_WITH__NEW_GEOMETRY')
    args=parser.parse_args()
    project=args.project
    old=args.old
    gdml_paths=[old/'nd_hall_with_lar_tms_nosand_CLEAN_NEW_GEOMETRY.gdml',
                 old/'GDML_FIELD_BLOCK_REALIGNMENT/nd_hall_80layers_GDML_REALIGNED_DIAGNOSTIC.gdml']
    reports=[]
    for p in gdml_paths:
        if not p.is_file(): raise FileNotFoundError(p)
        try: reports.append(summarize_one(project,p))
        except Exception as exc:
            reports.append({'gdml':str(p),'error':str(exc)})
            print(f'  AUDIT BLOCKED: {exc}')
    print('\n=== Representative raw-FLD continuity checks (40 kA) ===')
    cont=[]
    for thick in EXPECTED:
        for half in (1,2):
            p=project/f'inputs/40kA/Plate{half}_{thick}.fld'
            try:
                r=fld_face_continuity(p)
                cont.append(r)
                print(f'  {p.name}: faces={r["shared_faces"]}, jumps >0.1T={r["jump_over_0p1T_fraction"]:.1%}, '
                      f'max normal jump={r["max_normal_jump_T"]:.3f} T')
            except Exception as exc:
                cont.append({'file':p.name,'error':str(exc)})
                print('  BLOCKED:',p.name,exc)
    out=project/'output/GDML_MAPPER_AUDIT_READONLY_V2.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps({'gdml_audits':reports,'field_continuity_40kA_representative':cont,
                               'limitations':['No mapper/GDML inputs modified',
                                              'GDML solids modeled only when all target steel solids are boxes',
                                              'Does not certify physical continuity or simulation field reader',
                                              'GDML must be interpreted in same coordinate frame as mapper']},indent=2)+'\n')
    print('\nSaved:',out)
    blocked=sum('error' in r for r in reports)
    print(f'GEOMETRY AUDITS: {len(reports)-blocked} parsed, {blocked} blocked')
    if blocked:
        print('GDML GEOMETRY AUDIT INCOMPLETE — inspect blocking errors; no simulation approval.')
    else:
        print('READ-ONLY AUDIT FINISHED — geometry results are diagnostics, not simulation approval.')

if __name__=='__main__':
    main()
