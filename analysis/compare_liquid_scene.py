"""Compare co-configured liquid PSD experiments on common samples, without OMB gates."""
import csv
import json
from pathlib import Path
import h5py
import numpy as np
from compare_tb_h import histfit

HIGH = [9, 10] + list(range(19, 27))


def load(file):
    with h5py.File(file, 'r') as f:
        assert float(f['meta_out/nfail'][0, 0]) == 0
        def text(obj):
            return ''.join(chr(int(v)) for v in obj[()].ravel())
        return dict(file=str(file), tb=f['TbMap'][()], raw=f['TbMap_raw'][()],
                    valid=f['valid_mask'][()].astype(bool), raw_valid=f['valid_mask_raw'][()].astype(bool),
                    obs=np.concatenate([f['TA_MWRI_imag'][()], f['TA_MWRI_sound'][()]], axis=0),
                    coordinates=[f[n][()] for n in ('Lat_MWRI_imag','Long_MWRI_imag','Lat_MWRI_sound','Long_MWRI_sound')],
                    input_identity=text(f['meta_out/run_config/scene_inputs']))


def cold(values):
    subset=values[values < 240]
    return float(np.percentile(values, 1)), float(subset.mean()) if subset.size else None


def compare(files, folder, joint_test=False):
    models={name:load(file) for name,file in files.items()};ref=models['Control']
    for name, model in models.items():
        assert model['input_identity']==ref['input_identity'], name
        assert np.array_equal(model['obs'],ref['obs'],equal_nan=True), name
        assert all(np.array_equal(a,b,equal_nan=True) for a,b in zip(model['coordinates'],ref['coordinates'])), name
        assert np.array_equal(model['valid'],ref['valid']) and np.array_equal(model['raw_valid'],ref['raw_valid']), name
        assert model['tb'].shape==(26,100,492), model['tb'].shape
    rows=[];summary={}
    for stage,field,vfield in [('final','tb','valid'),('raw','raw','raw_valid')]:
        for ch in range(26):
            mask=np.logical_and.reduce([m[vfield][ch]&np.isfinite(m[field][ch]) for m in models.values()])
            mask &= np.isfinite(ref['obs'][ch]);assert mask.any()
            obs=ref['obs'][ch][mask];oq,oc=cold(obs)
            base=histfit(obs,ref[field][ch][mask])[0]
            for name,m in models.items():
                values=m[field][ch][mask];h=histfit(obs,values)[0];q,c=cold(values)
                rows.append(dict(model=name,stage=stage,channel=ch+1,n=int(mask.sum()),h=h,delta_h=h-base,
                                 q01_K=q,observed_q01_K=oq,mean_below240_K=c,observed_mean_below240_K=oc))
    for name in models:
        a=[r for r in rows if r['model']==name and r['stage']=='final']
        b=[r for r in rows if r['model']=='Control' and r['stage']=='final']
        gates=[]
        for ch in [9,23,26]:
            for key,obskey in [('q01_K','observed_q01_K'),('mean_below240_K','observed_mean_below240_K')]:
                x,y=a[ch-1],b[ch-1];ok=x[key] is not None and y[key] is not None and x[obskey] is not None
                ok=bool(ok and abs(x[key]-x[obskey])<=abs(y[key]-y[obskey])+1e-12)
                gates.append(dict(channel=ch,metric=key,passed=ok,
                                  candidate_error_K=abs(x[key]-x[obskey]) if x[key] is not None and x[obskey] is not None else None,
                                  control_error_K=abs(y[key]-y[obskey]) if y[key] is not None and y[obskey] is not None else None))
        hs=[a[ch-1]['h'] for ch in HIGH];bs=[b[ch-1]['h'] for ch in HIGH]
        summary[name]=dict(mean_h_26=float(np.mean([r['h'] for r in a])),mean_h_high=float(np.mean(hs)),
                           mean_h_low=float(np.mean([r['h'] for r in a if r['channel'] not in HIGH])),
                           channels_improved=sum(x['h']<y['h']-1e-12 for x,y in zip(a,b)),
                           channels_worsened=sum(x['h']>y['h']+1e-12 for x,y in zip(a,b)),
                           high_mean_improved=bool(np.mean(hs)<np.mean(bs)-1e-12),
                           high_all_no_worse=bool(all(x<=y+1e-12 for x,y in zip(hs,bs))),
                           cold_gates=gates,cold_pass_count=sum(g['passed'] for g in gates),
                           high_mean_and_cold_pass=bool(np.mean(hs)<np.mean(bs)-1e-12 and all(g['passed'] for g in gates)))
    report=dict(status='complete',scene='20240113_1844_1150to1250',models=summary,files={n:str(f) for n,f in files.items()},
                common_masks_equal=True,h_lower_is_better=True,low_frequency_allowed_to_change=True,
                acceptance='Report per-channel and mean h; retain six CH9/23/26 cold-tail checks against same-input G16; no OMB acceptance',
                h_definition='0..400K, 1K bins, zeros 0.1, log10, observed nonempty-bin denominator; final is primary, raw diagnostic',
                joint_test=joint_test,default_changed=False,independent_scenes=1)
    folder=Path(folder);folder.mkdir(exist_ok=True)
    with (folder/'channels.csv').open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (folder/'metrics.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
