"""Rank fixed-column seg2 contributions using existing optics and native layer widths."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.io import savemat


def widths_m(height_km):
    """Match do_tb_gvh94/Dtb94: forward differences, final width repeated, m1=1."""
    h=np.asarray(height_km,dtype=float)
    assert h.ndim==1 and len(h)>=2 and np.isfinite(h).all()
    diff=np.diff(h)
    assert np.all(diff>0), 'Non-increasing native heights'
    return np.r_[diff,diff[-1]]*1000


def weighted_pair(id1,id4,width,production_id):
    assert width>0 and production_id in (1,4)
    metrics={}
    for name,field in [('abs','absorption_after_r_m1'),('sca','scattering_after_r_m1'),('transport','transport_scattering_after_r_m1')]:
        a,b=float(id1[field])*width,float(id4[field])*width
        current=a if production_id==1 else b
        metrics.update({f'tau_{name}_ID1':a,f'tau_{name}_ID4':b,
                        f'tau_{name}_production':current,
                        f'delta_tau_{name}_replace_cold_ID4_with_ID1':a-current})
    return metrics


def write_csv(path,rows):
    with path.open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def run(pdir,packets,optics,output):
    assert not output.exists()
    old=json.loads((optics/'summary.json').read_text())
    original=list(csv.DictReader((optics/'layers.csv').open()))
    assert old['seg2_layers']==98 and len(original)==1680 and old['fallback_bins']==0
    pairs={}
    for row in original:
        k=tuple(int(row[n]) for n in ('group','fov','line','level','channel','sideband'))
        pairs.setdefault(k,{})[int(row['habit_id'])]=row
    inputs={};small={};proofs=[]
    for group in (1,2):
        path=packets/f'group{group}.mat'
        with h5py.File(path,'r') as f:
            a={n:f[n][()] for n in ('atm','pin','ids','fov','line','valid','sel_map')}
            for n in ('sample_atm_abs_error','sample_pin_relative_error'):
                assert f['proof/'+n][()].item()==0
            atm=a['atm'].transpose(2,1,0);pin=a['pin'].transpose(2,1,0)
            fv,li=a['fov'].ravel(),a['line'].ravel()
            assert atm.shape==(5,60,9) and a['valid'].all()
            for i in range(5):
                inputs[(group,int(fv[i]),int(li[i]))]=(atm[i],pin[i],widths_m(atm[i,:,0]))
            # Retain only compact fixed-column diagnostics, not LUTs or scene caches.
            small[f'group{group}']=dict(atm=atm,pin=pin,ids=a['ids'].T,
                fov=fv,line=li,valid=a['valid'].ravel(),sel_map=a['sel_map'].T)
            proofs.append(dict(group=group,packet_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    combined={}
    for k,v in pairs.items():
        assert set(v)=={1,4}
        grp,fv,li,lev,ch,sb=k;atm,pin,width=inputs[k[:3]]
        a,b=v[1],v[4];pid=int(a['production_habit_id'])
        assert float(a['temperature_K'])==float(atm[lev-1,2])
        assert float(a['pressure_hPa'])==float(atm[lev-1,1])
        key=k[:-1]
        metrics=weighted_pair(a,b,float(width[lev-1]),pid)
        weight=float(a['sideband_weight'])
        if key not in combined:
            combined[key]=dict(group=grp,fov=fv,line=li,level=lev,channel=ch,production_habit_id=pid,
                temperature_K=float(a['temperature_K']),pressure_hPa=float(a['pressure_hPa']),
                height_km=float(atm[lev-1,0]),layer_thickness_m=float(width[lev-1]),
                r_ID1=float(a['r']),r_ID4=float(b['r']),
                P3_seg2_mass_kgm3=float(a['P3_mass_kgm3']),
                P3_seg2_path_kgm2=float(a['P3_mass_kgm3'])*float(width[lev-1]),
                sideband_weight_sum=0.,**{n:0. for n in metrics})
        r=combined[key];r['sideband_weight_sum']+=weight
        for n,x in metrics.items():r[n]+=weight*x
    rows=list(combined.values());assert len(rows)==472
    assert all(r['sideband_weight_sum']==1. for r in rows)
    columns=[];top=[];extremes=[]
    expected_columns={(g,fv,li,a['channel']) for g,fv,li in inputs for a in old['frequency_plan'] if a['group']==g}
    metric_names=[n for n in rows[0] if n.startswith('tau_') or n.startswith('delta_tau_')]
    for col in sorted(expected_columns):
        rr=[r for r in rows if (r['group'],r['fov'],r['line'],r['channel'])==col]
        totals={n:sum(r[n] for r in rr) for n in metric_names}
        current=totals['tau_transport_production']
        changes=totals['delta_tau_transport_replace_cold_ID4_with_ID1']
        record=dict(zip(('group','fov','line','channel'),col));record.update(layers=len(rr),**totals)
        record['transport_relative_change_replace_cold_ID4_with_ID1']=changes/current if current>0 else None
        columns.append(record)
        if not rr:continue  # Valid columns without seg2 retain explicit zero totals.
        for n,label in [('tau_transport_production','production_transport'),('delta_tau_transport_replace_cold_ID4_with_ID1','absolute_counterfactual_transport_change')]:
            winner=max(rr,key=lambda r:abs(r[n]))
            info={k:winner[k] for k in ['group','fov','line','channel','level','temperature_K','pressure_hPa','height_km','layer_thickness_m','production_habit_id','r_ID1','r_ID4']}
            info.update(rank_by=label,value=winner[n],column_transport=current)
            top.append(info)
        for r in rr:
            r['production_transport_column_fraction']=r['tau_transport_production']/current if current>0 else 0.
            r['abs_counterfactual_transport_column_fraction']=abs(r['delta_tau_transport_replace_cold_ID4_with_ID1'])/current if current>0 else 0.
            if (r['group'],r['fov'],r['line'],r['level']) in [(1,93,33,23),(2,428,14,20)]:extremes.append(dict(r))
    assert len(columns)==50
    summary=dict(scope='same_fixed_columns_seg2_optical_thickness_only',rt_calls=0,default_changed=False,
        layers=98,layer_channel_rows=len(rows),column_channel_rows=len(columns),zero_seg2_column_channels=sum(r['layers']==0 for r in columns),input_proofs=proofs,
        native_thickness='h[i]=altitude[i+1]-altitude[i], final altitude extrapolated by last spacing; km to m; m1=1',
        frequency_plan=old['frequency_plan'],top_layers=top,maximum_r_source_layers=extremes,
        source_optics_layers_sha256=hashlib.sha256((optics/'layers.csv').read_bytes()).hexdigest(),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limits=['Seg2 optical thickness only, not total atmosphere or other ice segments.',
        'Sideband optical thicknesses averaged only as a diagnostic; nonlinear RT and TB averaging not performed.',
        'Transport scattering tau is a moment diagnostic, not a replacement phase matrix or brightness Jacobian.',
        'Counterfactual affects only production-ID4 layers; no production selection or r rule changed.',
        'No claim of h or cold-tail improvement; original source columns are not an unbiased scene sample.'])
    encoded=json.dumps(summary,indent=2);output.mkdir(parents=True,exist_ok=False)
    write_csv(output/'layers.csv',rows);write_csv(output/'columns.csv',columns)
    savemat(str(output/'diagnostic_inputs.mat'),small,do_compression=True)
    (output/'summary.json').write_text(encoded)
    print('PASS layer_channel_rows=472 column_channel_rows=50 input_temperature_pressure_match=0 RT=0')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ('pdir','packets','optics','output'):parser.add_argument(n,type=Path)
    run(**vars(parser.parse_args()))
