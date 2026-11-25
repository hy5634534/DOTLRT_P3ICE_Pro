"""Summarize full native fixed-G16 optics; no new optical or RT calculations."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def summarize(folder,pdir):
    target=folder/'contributions.json';assert not target.exists()
    report=json.loads((folder/'summary.json').read_text())
    assert report['status']=='fixed_G16_optics_complete' and report['rt_calls']==0
    raw=list(csv.DictReader((folder/'layers.csv').open()))
    catalog=json.loads((pdir/'data/habit_lut_arts34_v1.mat.json').read_text())
    grouped={}
    for r in raw:
        key=tuple(int(r[n]) for n in ('group','fov','line','level','channel'))
        grouped.setdefault(key,[]).append(r)
    rows=[]
    for key,rr in sorted(grouped.items()):
        assert abs(math.fsum(float(r['sideband_weight']) for r in rr)-1)<=1e-15
        assert max(float(r['r']) for r in rr)-min(float(r['r']) for r in rr)<=1e-12
        h=int(rr[0]['habit_id'])
        row=dict(zip(('group','fov','line','level','channel'),key))
        row.update(habit_id=h,arts_id=int(catalog['arts_ids'][h-1]),habit_name=catalog['names'][h-1],
            temperature_K=float(rr[0]['temperature_K']),pressure_hPa=float(rr[0]['pressure_hPa']),
            r=float(rr[0]['r']),fallback_mass_fraction=float(rr[0]['fallback_mass_fraction']))
        for n in ('tau_absorption','tau_scattering','tau_transport','tau_all_ice_absorption','tau_all_ice_transport'):
            row[n]=math.fsum(float(r[n])*float(r['sideband_weight']) for r in rr)
        row['tau_transport_before_r']=math.fsum(float(r['scattering_before_r_m1'])*(1-float(r['g']))*float(r['layer_thickness_m'])*float(r['sideband_weight']) for r in rr)
        row['tau_absorption_before_r']=math.fsum(float(r['absorption_before_r_m1'])*float(r['layer_thickness_m'])*float(r['sideband_weight']) for r in rr)
        assert math.isclose(row['tau_transport_before_r']*row['r'],row['tau_transport'],rel_tol=1e-12,abs_tol=1e-300)
        row['delta_tau_transport_from_r']=row['tau_transport']-row['tau_transport_before_r']
        rows.append(row)
    columns=[];tops=[]
    plan=report['frequency_plan']
    compact=json.loads((pdir/'logs/seg4_fixed_id_optical_audit_proposal_20261114.json').read_text())['column_contexts']
    expected={(a['group'],fv,li,a['channel']) for a in plan for fv,li in compact['imaging' if a['group']==1 else 'sounding']}
    for key in sorted(expected):
        rr=[r for r in rows if (r['group'],r['fov'],r['line'],r['channel'])==key]
        total=math.fsum(r['tau_transport'] for r in rr)
        before=math.fsum(r['tau_transport_before_r'] for r in rr)
        col=dict(zip(('group','fov','line','channel'),key))
        col.update(layers=len(rr),tau_seg4_transport=total,tau_seg4_transport_before_r=before,
            relative_change_from_r=total/before-1 if before else None,
            tau_seg4_absorption=math.fsum(r['tau_absorption'] for r in rr),
            tau_seg4_absorption_before_r=math.fsum(r['tau_absorption_before_r'] for r in rr),
            tau_transport_flagged_r=math.fsum(r['tau_transport'] for r in rr if abs(r['r']-1)>.2),
            tau_all_ice_transport_in_seg4_active_layers=math.fsum(r['tau_all_ice_transport'] for r in rr))
        columns.append(col)
        for r in rr:r['column_seg4_transport_fraction']=r['tau_transport']/total if total else 0.
        for metric in ('tau_transport','delta_tau_transport_from_r'):
            top=sorted(rr,key=lambda r:abs(r[metric]),reverse=True)[:3]
            tops.append(dict(column=key,rank_by=metric,layers=top))
    extremes=[r for r in rows if (r['group'],r['fov'],r['line'],r['level']) in ((1,77,49,24),(2,368,33,24))]
    summary=dict(status='fixed_G16_native_seg4_contributions_complete',rt_calls=0,default_changed=False,
        source_native_layers_sha256=hashlib.sha256((folder/'layers.csv').read_bytes()).hexdigest(),
        layer_channel_rows=len(rows),columns=columns,top_layers=tops,maximum_r_sources=extremes,
        definitions=dict(tau_transport='native seg4 scattering*(1-g)*native forward layer width',
            before_r='Native pre-normalization optics at the same PSD; diagnostic decomposition, not a proposed production mode',
            sidebands='Equal-weight optical-depth mean for diagnosis; not channel RT or TB synthesis'),
        limits=['The all-ice denominator includes only seg4-active layers, not the whole column.',
                'No liquid or gas, RT Jacobian, beam convolution, TB, h or accuracy evaluation.',
                'Fixed columns are not a representative full-scene sample.',
                'Fallback mass coverage is not fallback optical contribution; no component separation claimed.'])
    encoded=json.dumps(summary,indent=2)
    for name,rr in [('layer_contributions',rows),('column_contributions',columns)]:
        with (folder/f'{name}.csv').open('x',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rr[0]));writer.writeheader();writer.writerows(rr)
    target.write_text(encoded)
    print(f'PASS: {len(raw)} native frequency rows -> {len(rows)} diagnostic layer/channel rows; {len(columns)} columns; r decomposition <=1e-12; RT=0')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path);parser.add_argument('pdir',type=Path)
    summarize(**vars(parser.parse_args()))
