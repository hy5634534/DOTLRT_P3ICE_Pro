"""Mass-path prioritization of existing fixed-ID diagnostics; no optics, WRF or RT."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat

from audit_psd_mass import ice_grid,segment_r,selected_ids
from seg2_optical_contributions import widths_m


def run(pdir,output):
    assert not output.exists()
    source=pdir/'results/seg2_optical_contributions_20261114_v1/diagnostic_inputs.mat'
    q=loadmat(str(source),simplify_cells=True)
    previous=pdir/'results/fixed_habit_mass_extremes_20261114_v1/layers.csv'
    old={tuple(int(r[k]) for k in ('group','fov','line','level','segment')):r for r in csv.DictReader(previous.open())}
    with h5py.File(pdir/'data/habit_lut_arts34_v1.mat','r') as f:lut=f['habit_lut'][:,:2,:].transpose(2,1,0)
    catalog=json.loads((pdir/'data/habit_lut_arts34_v1.mat.json').read_text())
    rows=[];columns=[];replay=[];keys=set();maxclosure=0.
    for group in (1,2):
        a=q[f'group{group}']
        for pixel in range(5):
            dz=widths_m(a['atm'][pixel,:,0]);fv=int(a['fov'][pixel]);li=int(a['line'][pixel])
            start=len(rows)
            for level in range(1,60):
                pin=a['pin'][pixel,level]
                if pin[1]<=0 or pin[2]<=0:continue
                d,seg,mass,w=ice_grid(pin)
                nw=np.exp(math.log(pin[2])+pin[0]*np.log(d)-pin[1]*d+math.log(8e-6))
                ids=selected_ids(a['atm'][pixel,level,2],pin[3],pin[4],a['ids'][level,pixel],a['sel_map'])
                for s in (1,2,3,4):
                    mask=seg==s
                    if not mask.any():continue
                    h=int(ids[s]);raw=lut[:,:,h-1] if h else None
                    r,coverage=segment_r(d[mask],mass[mask],w[mask],raw)
                    n=nw[mask];dm=d[mask];m=mass[mask];hybrid=m.copy()
                    if h:
                        raw=raw[raw[:,0]>0];inside=(dm>=raw[0,0])&(dm<=raw[-1,0])
                        v=np.interp(np.log10(dm[inside]),np.log10(raw[:,0]),raw[:,1])
                        hybrid[inside]=917*math.pi/6*v**3
                    target=float(np.dot(m,n));before=float(np.dot(hybrid,n))
                    closure=abs(r*before/target-1) if target>0 else 0.
                    maxclosure=max(maxclosure,closure);assert closure<=1e-12
                    key=(group,fv,li,level+1,s)
                    if key in old:
                        assert h==int(old[key]['habit_id'])
                        replay.append(abs(r-float(old[key]['r_8um'])));keys.add(key)
                    rows.append(dict(group=group,fov=fv,line=li,level=level+1,segment=s,
                        habit_id=h,arts_id=int(catalog['arts_ids'][h-1]) if h else 0,
                        habit_name=catalog['names'][h-1] if h else 'P3_soft_sphere',
                        saved_seg4_id=int(a['ids'][level,pixel]),temperature_K=float(a['atm'][pixel,level,2]),
                        pressure_hPa=float(a['atm'][pixel,level,1]),Frime=float(pin[3]),rho_rime_kgm3=float(pin[4]),
                        layer_thickness_m=float(dz[level]),r=r,coverage=coverage,flagged=bool(abs(r-1)>.2),
                        P3_mass_kgm3=target,hybrid_mass_before_r_kgm3=before,
                        P3_path_kgm2=target*float(dz[level]),N_segment_m3=float(n.sum()),
                        effective_N_after_r_m3=float(n.sum())*r,mass_closure_relative_error=closure,
                        prior_reference_row=key in old))
            rr=rows[start:];total=sum(r['P3_path_kgm2'] for r in rr)
            for s in (1,2,3,4):
                subset=[r for r in rr if r['segment']==s];path=sum(r['P3_path_kgm2'] for r in subset)
                flagged=sum(r['P3_path_kgm2'] for r in subset if r['flagged'])
                for r in subset:
                    r['column_segment_mass_fraction']=r['P3_path_kgm2']/path if path else 0.
                    r['column_all_ice_mass_fraction']=r['P3_path_kgm2']/total if total else 0.
                columns.append(dict(group=group,fov=fv,line=li,segment=s,layers=len(subset),
                    P3_path_kgm2=path,column_all_ice_path_kgm2=total,
                    segment_fraction_of_ice_path=path/total if total else None,
                    flagged_path_kgm2=flagged,flagged_fraction_of_segment_path=flagged/path if path else None))
    assert keys==set(old) and len(replay)==213 and max(replay)<=1e-12
    seg4=[r for r in rows if r['segment']==4 and r['P3_path_kgm2']>0]
    summary=dict(scope='10_geometry_column_contexts_mass_only_not_scene_statistics',rt_calls=0,default_changed=False,
        physical_rules_changed=False,source_compact_inputs_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        replayed_reference_rows=len(replay),max_r_replay_abs_error=max(replay),max_mass_closure_relative_error=maxclosure,
        baseline_rows_without_continuous_reference=sum(not r['prior_reference_row'] for r in rows if r['segment'] in (2,4)),
        top_seg4_mass_layers=sorted(seg4,key=lambda r:r['P3_path_kgm2'],reverse=True)[:12],
        seg4_maximum_r_source_layers=[r for r in seg4 if (r['group'],r['fov'],r['line'],r['level']) in ((1,77,49,24),(2,368,33,24))],
        by_segment={str(s):dict(path_sum_over_sample_contexts=sum(r['P3_path_kgm2'] for r in rows if r['segment']==s),
            flagged_path_sum_over_sample_contexts=sum(r['P3_path_kgm2'] for r in rows if r['segment']==s and r['flagged'])) for s in (1,2,3,4)},
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limits=['Mass paths use native RT forward layer widths; not an independent WRF IWP diagnosis.',
        'Samples and geometry groups are not area-weighted or independent scene statistics.',
        'Mass importance is not optical importance or TB sensitivity; new seg4 optics not computed.',
        'Effective number is interpretation of uniform r scaling; original P3 and WRF number inputs are unchanged.'])
    encoded=json.dumps(summary,indent=2);output.mkdir(parents=True,exist_ok=False)
    for name,rr in [('layers',rows),('columns',columns)]:
        with (output/f'{name}.csv').open('x',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rr[0]));writer.writeheader();writer.writerows(rr)
    (output/'summary.json').write_text(encoded)
    print('PASS: 213 reference r replays <=1e-12; mass closure <=1e-12; 40 column/segment totals; RT=0')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdir',type=Path);parser.add_argument('output',type=Path)
    run(**vars(parser.parse_args()))
