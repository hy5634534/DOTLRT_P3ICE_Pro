"""Fixed ID1/ID4 seg2 optical audit; no selection, RT, compilation or cache writes."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np

from audit_psd_mass import ice_grid, segment_r, selected_ids


CHANNELS=(9,10,19,20,21,22,23,24,25,26)
LEGACY_FREQUENCIES=np.array([89.,165.5,176.31,179.91,181.31])


def habit_optics(d, temperature, raw):
    """Native linear-in-logD interpolation of ext/abs/g, with T clamped first."""
    raw=raw[raw[:,0]>0]
    assert len(raw)>=2 and np.all(np.diff(raw[:,0])>0)
    # This audited sample has complete support. Never invent a fallback value.
    assert np.all((d>=raw[0,0]) & (d<=raw[-1,0])), 'Soft-sphere fallback required; stop audit'
    tc=min(max(temperature,190.),270.)
    it=0 if tc<=230 else 1
    a=(tc-(190+40*it))/40
    optics=raw[:,2:].reshape(len(raw),3,3)
    nodal=optics[:,it,:]*(1-a)+optics[:,it+1,:]*a
    out=np.column_stack([np.interp(np.log10(d),np.log10(raw[:,0]),nodal[:,j]) for j in range(3)])
    assert np.isfinite(out).all() and np.all(out[:,:2]>=0) and np.all(abs(out[:,2])<=1+1e-12)
    return out


def integrate_seg2(pin, temperature, raw):
    d,seg,mass,weight=ice_grid(pin)
    mask=(seg==2)&(weight>0)
    assert mask.any()
    d,mass,weight=d[mask],mass[mask],weight[mask]
    r,coverage=segment_r(d,mass,weight,raw[:,:2])
    assert coverage==1., 'No partial-coverage shortcut allowed'
    values=habit_optics(d,temperature,raw)
    nw=np.exp(math.log(pin[2])+pin[0]*np.log(d)-pin[1]*d+math.log(8e-6))
    extinction,absorption,asymmetry=values.T
    scattering=np.maximum(extinction-absorption,0.)
    pre_abs=float(np.dot(absorption,nw));pre_sca=float(np.dot(scattering,nw))
    pre_gs=float(np.dot(asymmetry*scattering,nw))
    number=float(nw.sum());p3mass=float(np.dot(mass,nw))
    v=np.interp(np.log10(d),np.log10(raw[raw[:,0]>0,0]),raw[raw[:,0]>0,1])
    habitmass=float(np.dot(917*math.pi/6*v**3,nw))
    g=pre_gs/pre_sca if pre_sca>0 else 0.
    result=dict(r=r,coverage=coverage,temperature_clamped=bool(temperature<190 or temperature>270),
        N_seg2_m3=number,effective_N_after_r_m3=r*number,
        P3_mass_kgm3=p3mass,ARTS_mass_before_r_kgm3=habitmass,ARTS_mass_after_r_kgm3=r*habitmass,
        mass_closure_relative_error=abs(r*habitmass/p3mass-1),
        absorption_before_r_m1=pre_abs,scattering_before_r_m1=pre_sca,
        absorption_after_r_m1=r*pre_abs,scattering_after_r_m1=r*pre_sca,
        extinction_after_r_m1=r*(pre_abs+pre_sca),g=g,
        transport_scattering_after_r_m1=r*(pre_sca-pre_gs),
        active_bins=len(d),ext_less_than_abs_bins=int(np.count_nonzero(extinction<absorption)))
    assert result['mass_closure_relative_error']<=1e-12
    return result


def frequency_plan(fixture,bank):
    plan=[]
    freqs=bank['freqs5'][()].ravel()/1e9
    for ch in CHANNELS:
        c=fixture[fixture['F/groups'][()].ravel()[ch-1]]['C']
        grp=int(c['grp'][()].item());pol=int(c['pol_index'][()].item())
        frs=c['frs'][()].ravel();luts=c['frequency_lut'][()].ravel()
        assert len(frs)==len(luts) and not np.any(c['skip_sb'][()])
        for j,(fr,ref) in enumerate(zip(frs,luts)):
            slot=int(np.argmin(abs(fr-LEGACY_FREQUENCIES)))
            # Use the effective native slot, not the first slot's nominal frequency.
            actual=np.stack([fixture[ref][h-1,2+slot*9:11+slot*9,:].T for h in (1,4)])
            match=[]
            for k,ff in enumerate(freqs):
                expected=np.stack([bank['habit_lut'][h-1,2+k*9:11+k*9,:].T for h in (1,4)])
                if np.array_equal(actual,expected):match.append((k,float(ff)))
            assert len(match)==1
            k,optical_fr=match[0]
            raws={h:np.column_stack((bank['habit_lut'][h-1,:2,:].T,actual[i])) for i,h in enumerate((1,4))}
            plan.append(dict(channel=ch,group=grp,polarization='H' if pol==1 else 'V',
                             sideband=j+1,rt_frequency_GHz=float(fr),ARTS_frequency_GHz=optical_fr,
                             sideband_weight=1/len(frs),raws=raws))
    return plan


def write_csv(path,rows):
    with path.open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader();writer.writerows(rows)


def run(pdir,packets,output):
    assert not output.exists()
    baseline=list(csv.DictReader((pdir/'results/fixed_habit_mass_extremes_20261114_v1/layers.csv').open()))
    baseline={tuple(int(r[k]) for k in ('group','fov','line','level')):r for r in baseline if int(r['segment'])==2}
    fixture=pdir/'tests/tp2f43f613_f495_49ac_a3f4_570274c20fc9/diagnostic.mat'
    bank=pdir/'data/habit_lut_arts34_v1.mat'
    with h5py.File(fixture,'r') as f,h5py.File(bank,'r') as b:
        plan=frequency_plan(f,b)
    rows=[];seen=set();replay=0.;cache={};packet_proofs=[]
    for group in (1,2):
        path=packets/f'group{group}.mat'
        with h5py.File(path,'r') as f:
            pin=f['pin'][()].transpose(2,1,0);atm=f['atm'][()].transpose(2,1,0)
            fv,li,valid=(f[n][()].ravel() for n in ('fov','line','valid'))
            ids=f['ids'][()].T;table=f['sel_map'][()].T
            assert pin.shape==(5,60,5) and valid.all()
            for n in ('sample_atm_abs_error','sample_pin_relative_error'):
                assert f['proof/'+n][()].item()<=1e-12
            packet_proofs.append(dict(group=group,pixels=5,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        for pixel in range(5):
            for level in range(1,60):
                key=(group,int(fv[pixel]),int(li[pixel]),level+1)
                if key not in baseline:continue
                p=pin[pixel,level];temp=float(atm[pixel,level,2])
                chosen=int(selected_ids(temp,p[3],p[4],ids[level,pixel],table)[2])
                assert chosen==int(baseline[key]['habit_id'])
                seen.add(key)
                for item in [a for a in plan if a['group']==group]:
                    for habit in (1,4):
                        ck=key+(item['ARTS_frequency_GHz'],habit)
                        if ck not in cache:cache[ck]=integrate_seg2(p,temp,item['raws'][habit])
                        result=cache[ck]
                        if habit==chosen:
                            replay=max(replay,abs(result['r']-float(baseline[key]['r_8um'])))
                        row={k:v for k,v in item.items() if k!='raws'}
                        row.update(fov=key[1],line=key[2],level=key[3],habit_id=habit,
                            production_habit_id=chosen,temperature_K=temp,pressure_hPa=float(atm[pixel,level,1]),
                            Frime=float(p[3]),rho_rime_kgm3=float(p[4]),**result)
                        rows.append(row)
    assert seen==set(baseline) and replay<=1e-12
    # Average frequency-resolved optical coefficients for diagnosis only. This
    # does not commute with RT and is never called an effective channel TB.
    columns=[]
    for item in plan:
        for fv,li in sorted({(r['fov'],r['line']) for r in rows if r['channel']==item['channel']}):
            for h in (1,4):
                rr=[r for r in rows if r['channel']==item['channel'] and r['sideband']==item['sideband'] and r['fov']==fv and r['line']==li and r['habit_id']==h]
                layer_sca=sum(r['scattering_after_r_m1'] for r in rr)
                columns.append(dict(channel=item['channel'],sideband=item['sideband'],group=item['group'],
                    fov=fv,line=li,habit_id=h,rt_frequency_GHz=item['rt_frequency_GHz'],ARTS_frequency_GHz=item['ARTS_frequency_GHz'],
                    layers=len(rr),sum_layer_absorption_m1=sum(r['absorption_after_r_m1'] for r in rr),
                    sum_layer_scattering_m1=layer_sca,
                    scattering_weighted_g=sum(r['g']*r['scattering_after_r_m1'] for r in rr)/layer_sca if layer_sca>0 else 0.,
                    sum_layer_transport_scattering_m1=sum(r['transport_scattering_after_r_m1'] for r in rr)))
    summary=dict(scope='seg2_ID1_ID4_fixed_columns_optics_only',rt_calls=0,workers_started=0,
        default_changed=False,physical_selection_rules_changed=False,seg2_layers=len(seen),rows=len(rows),
        frequency_plan=[{k:v for k,v in a.items() if k!='raws'} for a in plan],input_proofs=packet_proofs,
        max_production_r_replay_error=replay,max_mass_closure_relative_error=max(r['mass_closure_relative_error'] for r in rows),
        fallback_bins=0,temperature_clamped_layer_keys=len({(r['group'],r['fov'],r['line'],r['level']) for r in rows if r['temperature_clamped']}),
        r_by_habit={str(h):dict(min=min(r['r'] for r in rows if r['habit_id']==h),max=max(r['r'] for r in rows if r['habit_id']==h)) for h in (1,4)},
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limits=['All positive-weight seg2 bins are in both habit tables; soft-sphere fallback not exercised or approximated.',
        'Optics reconstructed from saved inputs/LUT using native formulas; no native optical kernel or RT executed.',
        'Layer coefficient sums are not optical depth; no vertical thickness weighting or brightness prediction.',
        'Equal sideband weights recorded; no nonlinear RT or channel brightness synthesis attempted.',
        'Effective number after r is diagnostic: production scales optics and does not overwrite WRF or P3 inputs.',
        'Only seg2 compared; all other segments untouched. No claim about h improvement.'])
    encoded=json.dumps(summary,indent=2)
    output.mkdir(parents=True,exist_ok=False)
    write_csv(output/'layers.csv',rows);write_csv(output/'column_coefficients.csv',columns)
    (output/'summary.json').write_text(encoded)
    print('PASS',json.dumps({k:summary[k] for k in ('seg2_layers','rows','max_production_r_replay_error','max_mass_closure_relative_error','fallback_bins','r_by_habit')}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ('pdir','packets','output'):parser.add_argument(n,type=Path)
    run(**vars(parser.parse_args()))
