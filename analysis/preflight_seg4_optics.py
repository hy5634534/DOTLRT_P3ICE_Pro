"""Fixed-ID seg4 support audit; stop before optics if native online fallback is needed."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat

from audit_psd_mass import ice_grid,segment_r,selected_ids

C_NATIVE=2.99793e8


def online_mask(freq,diameter,volume_fraction,temp):
    x=np.pi*diameter/(C_NATIVE/(freq*1e9))
    required=(x<1e-6)|(x>150)|(volume_fraction<1e-4)|(volume_fraction>.995)
    if temp<180 or temp>273.15 or temp<=193.15+(273.15-180)/47:
        required=np.ones_like(required,dtype=bool)
    return required


def run(pdir,output):
    assert not output.exists()
    proposal=json.loads((pdir/'logs/seg4_fixed_id_optical_audit_proposal_20261114.json').read_text())
    source=pdir/proposal['inputs'];q=loadmat(str(source),simplify_cells=True)
    baseline={tuple(int(r[k]) for k in ('group','fov','line','level')):r for r in
              csv.DictReader((pdir/'results/fixed_habit_mass_extremes_20261114_v1/layers.csv').open()) if int(r['segment'])==4}
    with h5py.File(pdir/'data/habit_lut_arts34_v1.mat','r') as f:lut=f['habit_lut'][:,:2,:].transpose(2,1,0)
    rows=[];seen=set();replay=0.;layers={};fallback=set();online=set()
    for group in (1,2):
        a=q[f'group{group}']
        frequencies=sorted({x['rt_frequency_GHz'] for x in proposal['frequency_plan'] if x['group']==group})
        for pixel in range(5):
            for level in range(1,60):
                key=(group,int(a['fov'][pixel]),int(a['line'][pixel]),level+1)
                if key not in baseline:continue
                pin=a['pin'][pixel,level];temp=float(a['atm'][pixel,level,2])
                d,s,m,w=ice_grid(pin);mask=(s==4)&(w>0)
                assert mask.any()
                h=int(selected_ids(temp,pin[3],pin[4],a['ids'][level,pixel],a['sel_map'])[4])
                assert h==int(baseline[key]['habit_id'])
                raw=lut[:,:,h-1];raw=raw[raw[:,0]>0]
                r,cov=segment_r(d[mask],m[mask],w[mask],raw)
                replay=max(replay,abs(r-float(baseline[key]['r_8um'])));seen.add(key)
                fb=mask&((d<raw[0,0])|(d>raw[-1,0]))
                # Check positive native number weights, not an arbitrary tail cutoff.
                nw=pin[2]*d**pin[0]*np.exp(-pin[1]*d)*8e-6
                fb&=nw>0
                total=float(np.sum(m[mask]*nw[mask]));massfb=float(np.sum(m[fb]*nw[fb]))
                if fb.any():fallback.add(key)
                fv=np.minimum(m[fb]/(math.pi/6*d[fb]**3),917)/917
                for fr in frequencies:
                    required=online_mask(fr,d[fb],fv,temp)
                    if required.any():online.add(key)
                    online_mass=float(np.sum(m[fb][required]*nw[fb][required]))
                    x=np.pi*d[fb]/(C_NATIVE/(fr*1e9))
                    row=dict(group=group,fov=key[1],line=key[2],level=level+1,habit_id=h,
                        temperature_K=temp,frequency_GHz=fr,r=r,coverage=cov,
                        fallback_bins=int(np.count_nonzero(fb)),online_bins=int(np.count_nonzero(required)),
                        fallback_P3_mass_fraction=massfb/total if total else 0.,
                        online_P3_mass_fraction=online_mass/total if total else 0.,
                        online_due_temperature=bool(fb.any() and (temp<180 or temp>273.15 or temp<=193.15+(273.15-180)/47)),
                        online_due_size=bool(np.any((x<1e-6)|(x>150))),
                        online_due_density=bool(np.any((fv<1e-4)|(fv>.995))))
                    rows.append(row)
                layers[key]=dict(group=group,fov=key[1],line=key[2],level=level+1,habit_id=h,
                                 temperature_K=temp,r=r,coverage=cov,has_fallback=bool(fb.any()))
    assert seen==set(baseline) and len(seen)==115 and replay<=1e-12
    mex=pdir/'mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64'
    nm=subprocess.run(['nm','-D',str(mex)],capture_output=True,text=True,check=True)
    requested=['softmie_lookup','hydrometeor_p3_psd_habit','bhmie_','h2o_ice_diel']
    exported=[line for line in nm.stdout.splitlines() if any(n in line.lower() for n in requested)]
    assert 'mexfunction_' in nm.stdout.lower()
    report=dict(status='stopped_before_optical_totals',seg4_layers=115,complete_support_layers=115-len(fallback),
        fallback_layers=len(fallback),online_required_layers=len(online),cache_only_fallback_layers=len(fallback-online),
        max_r_replay_abs_error=replay,rt_calls=0,optical_integrations=0,default_changed=False,
        native_c_m_per_s=C_NATIVE,internal_optics_exports=exported,
        source_inputs_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        online_required_layer_keys=[layers[k] for k in sorted(online)],
        stop_reason='Exact native online soft-Mie fallback is required. Existing production MEX exposes no independent optical-function entry; compilation and RT are excluded by current authorization.',
        limits=['No bins omitted, no temperature/density/size clamping beyond production rules, no replacement by cached interpolation.',
                'No seg4 optical totals, optical ranking, TB or h produced.',
                'Mass fractions quantify P3 mass only, not optical error bounds.'],
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    encoded=json.dumps(report,indent=2);output.mkdir(parents=True,exist_ok=False)
    (output/'summary.json').write_text(encoded)
    with (output/'fallbacks.csv').open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print('PREFLIGHT_COMPLETE',json.dumps({k:report[k] for k in ('status','seg4_layers','fallback_layers','online_required_layers','cache_only_fallback_layers','max_r_replay_abs_error','optical_integrations')}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdir',type=Path);parser.add_argument('output',type=Path)
    run(**vars(parser.parse_args()))
