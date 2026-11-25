"""Mass-only fixed-ID extension to the four approved maximum-r source columns."""
import argparse
import csv
import hashlib
import json
import warnings
from pathlib import Path

import h5py
from scipy.integrate import IntegrationWarning

from audit_fixed_habit_mass import audit_layer
from audit_psd_mass import selected_ids


def key(row):
    return tuple(int(row[k]) for k in ('group','fov','line','level','segment'))


def run(packets, previous, extremes, output):
    assert not output.exists()
    controls = {key(r): r for r in csv.DictReader((previous/'layers.csv').open())}
    targets = {(1,93,33,23,2),(1,77,49,24,4),
               (2,428,14,20,2),(2,368,33,24,4)}
    baseline = {key(r): r for r in csv.DictReader(extremes.open()) if key(r) in targets}
    assert set(baseline)==targets
    rows, proofs = [], []
    with warnings.catch_warnings():
        warnings.simplefilter('error', IntegrationWarning)
        for group in (1,2):
            packet=packets/f'group{group}.mat'
            with h5py.File(packet,'r') as f:
                atm=f['atm'][()].transpose(2,1,0)
                pin=f['pin'][()].transpose(2,1,0)
                ids=f['ids'][()].T
                lut=f['lut'][()].transpose(2,1,0)
                table=f['sel_map'][()].T
                fv,li,valid=(f[n][()].ravel() for n in ('fov','line','valid'))
                assert atm.shape==(5,60,9) and pin.shape==(5,60,5)
                expected={(1,34),(260,34),(268,34)} | ({(93,33),(77,49)} if group==1 else {(428,14),(368,33)})
                assert set(zip(fv,li))==expected and valid.all()
                proof={n:float(f['proof/'+n][()].item()) for n in
                       ('sample_atm_abs_error','sample_pin_relative_error','rt_calls','pixels')}
                assert proof['sample_atm_abs_error']<=1e-12 and proof['sample_pin_relative_error']<=1e-12
                assert proof['rt_calls']==0
                proof.update(group=group,packet_sha256=hashlib.sha256(packet.read_bytes()).hexdigest())
                proofs.append(proof)
            for pixel in range(5):
                for level in range(1,60):
                    p=pin[pixel,level]
                    if p[1]<=0 or p[2]<=0:
                        continue
                    hs=selected_ids(atm[pixel,level,2],p[3],p[4],ids[level,pixel],table)
                    for segment in (2,4):
                        h=int(hs[segment])
                        r=audit_layer(p,segment,lut[:,:,h-1] if h else None)
                        if r is None:
                            continue
                        r.update(group=group,fov=int(fv[pixel]),line=int(li[pixel]),level=level+1,
                                 segment=segment,habit_id=h,saved_seg4_id=int(ids[level,pixel]))
                        k=key(r)
                        if k in controls:
                            old=controls[k]
                            assert h==int(old['habit_id'])
                            r['control_r_difference']=abs(r['r_8um']-float(old['r_8um']))
                            r['control_reference_difference']=abs(r['reference_r']-float(old['reference_r']))
                            assert max(r['control_r_difference'],r['control_reference_difference'])<=1e-12
                        if k in baseline:
                            old=baseline[k]
                            assert h==int(old['habit_id'])
                            r['extreme_r_difference']=abs(r['r_8um']-float(old['r']))
                            assert r['extreme_r_difference']<=1e-12
                        rows.append(r)
    actual={key(r) for r in rows}
    assert set(controls)<=actual and targets<=actual
    summary=dict(scope='three_control_columns_and_four_maximum_upward_r_sources_two_geometries',
                 rows=len(rows),rt_calls=0,workers_started=0,default_changed=False,
                 fixed_saved_ids=True,input_proofs=proofs,control_rows=len(controls),
                 max_control_r_difference=max(r.get('control_r_difference',0) for r in rows),
                 max_control_reference_difference=max(r.get('control_reference_difference',0) for r in rows),
                 maximum_source_checks=[r for r in rows if key(r) in targets],segments={})
    for s in (2,4):
        rr=[r for r in rows if r['segment']==s]
        summary['segments'][str(s)]=dict(rows=len(rr),r8_range=[min(r['r_8um'] for r in rr),max(r['r_8um'] for r in rr)],
            reference_range=[min(r['reference_r'] for r in rr),max(r['reference_r'] for r in rr)],
            r8_flagged=int(sum(abs(r['r_8um']-1)>.2 for r in rr)),
            reference_flagged=int(sum(abs(r['reference_r']-1)>.2 for r in rr)),
            flag_changed_rows=int(sum((abs(r['r_8um']-1)>.2)!=(abs(r['reference_r']-1)>.2) for r in rr)),
            max_relative_r_error={str(d):max(abs(r[f'relative_r_error_{d}um']) for r in rr if f'r_{d}um' in r) for d in (8,4,2)},
            max_segment_tail_fraction=max(r['P3_segment_mass_outside_nominal_fraction'] for r in rr),
            max_global_window_edge_effect=max(abs(r['global_window_edge_factor_8um']-1) for r in rr))
    summary.update(max_reference_error_estimate=max(r['reference_error_estimate'] for r in rows),
                   max_reference_relative_change=max(r['reference_relative_change'] for r in rows),
                   script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   limits='Maximum upward corrections, not all full-scene extrema. Mass only; no optics, TB or h. Reference quadrature error is an estimate.')
    encoded=json.dumps(summary,indent=2)
    output.mkdir(parents=True,exist_ok=False)
    with (output/'layers.csv').open('x',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader();writer.writerows(rows)
    (output/'summary.json').write_text(encoded)
    print(encoded)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('packets','previous','extremes','output'):
        parser.add_argument(name,type=Path)
    run(**vars(parser.parse_args()))
