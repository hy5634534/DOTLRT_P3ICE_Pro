"""Fixed-ID mass-only decomposition on saved columns; no selection or RT."""
import argparse
import csv
import hashlib
import json
import math
import warnings
from pathlib import Path

import h5py
import numpy as np
from scipy.integrate import IntegrationWarning, quad
from scipy.special import gammainc, gammaincc, gammaln

from audit_psd_mass import ice_grid, ice_regime, segment_r, selected_ids


def moment(mu, lam, power, lower, upper):
    """Analytic incomplete-Gamma integral with the PSD peak scaled to one."""
    if upper <= lower:
        return 0.
    a = mu + power + 1
    x, y = lam * lower, lam * upper
    fraction = (gammaincc(a, x) - gammaincc(a, y) if gammainc(a, x) > .5
                else gammainc(a, y) - gammainc(a, x))
    assert fraction >= 0
    peak = mu * math.log(mu / lam) - mu if mu > 0 else 0.
    return float(math.exp(gammaln(a) - a * math.log(lam) - peak) * fraction)


def reference(mu, lam, coefficient, power, lower, upper, raw, tolerance):
    """Exact P3 moment plus quadrature of the actual log-Dveq interpolation."""
    p3 = coefficient * moment(mu, lam, power, lower, upper)
    if raw is None or p3 == 0:
        return p3, p3, 0.
    raw = raw[raw[:, 0] > 0]
    left, right = max(lower, raw[0, 0]), min(upper, raw[-1, 0])
    if right <= left:
        return p3, p3, 0.
    covered = coefficient * moment(mu, lam, power, left, right)
    # Integrate over lambda*D to keep the exponential's numerical scale fixed.
    peak = mu * math.log(mu / lam) - mu if mu > 0 else 0.
    def integrand(u):
        d = u / lam
        v = float(np.interp(math.log10(d), np.log10(raw[:, 0]), raw[:, 1]))
        mass = 917 * math.pi / 6 * v ** 3
        return mass * math.exp(mu * math.log(d) - u - peak) / lam
    points = np.r_[left, raw[(raw[:, 0] > left) & (raw[:, 0] < right), 0], right]
    habit, error = 0., 0.
    for a, b in zip(points[:-1], points[1:]):
        value, estimate = quad(integrand, lam*a, lam*b, epsabs=1e-200,
                               epsrel=tolerance, limit=100)
        habit += value
        error += estimate
    return p3, p3 - covered + habit, error


def segment_bounds(pin, segment):
    dth, dgr, dcr, cgp, csr, dsr = ice_regime(pin[3], pin[4])
    if segment == 2:
        return dth, dgr, .0121, 1.9
    return max(dth, dgr, dcr), math.inf, csr, dsr


def audit_layer(pin, segment, raw):
    mu, lam = pin[:2]
    lower, upper, coefficient, power = segment_bounds(pin, segment)
    dm = (mu + 1) / lam
    lo, hi = max(2e-6, dm/50), min(.08, dm*50)
    if hi <= lo:
        hi = lo*2
    a, b = max(lo, lower), min(hi, upper)
    if b <= a:
        return None
    p, h, error = reference(mu, lam, coefficient, power, a, b, raw, 1e-8)
    p_fine, h_fine, fine_error = reference(mu, lam, coefficient, power, a, b, raw, 1e-10)
    if p == 0 or h == 0:
        return None
    convergence = abs(h_fine-h)/h_fine
    # Diagnostic accuracy requirement, never a production eligibility threshold.
    assert convergence <= 1e-6 and fine_error/h_fine <= 1e-6
    nominal_r = p_fine/h_fine
    full_p = coefficient * moment(mu, lam, power, lower, upper)
    row = dict(reference_r=nominal_r, reference_relative_change=convergence,
               reference_error_estimate=fine_error/h_fine,
               nominal_lower_m=a, nominal_upper_m=b,
               P3_segment_mass_outside_nominal_fraction=1-p_fine/full_p)
    for dd in [8e-6, 4e-6, 2e-6]:
        d, seg, mass, weight = ice_grid(pin, dd)
        mask = seg == segment
        if not mask.any():
            continue
        r, cov = segment_r(d[mask], mass[mask], weight[mask], raw)
        # Actual bins cover whole cells; their edges differ from nominal lo/hi.
        edge_lo = max((max(1, math.ceil(lo/dd))-1)*dd, lower)
        edge_hi = min(math.ceil(hi/dd)*dd, upper)
        ep, eh, _ = reference(mu, lam, coefficient, power, edge_lo, edge_hi, raw, 1e-10)
        if ep == 0 or eh == 0:
            continue
        edge_r = ep/eh
        tag = str(round(dd*1e6))
        row.update({
            'r_'+tag+'um': r,
            'coverage_'+tag+'um': cov,
            'quadrature_segment_assignment_factor_'+tag+'um': r/edge_r,
            'global_window_edge_factor_'+tag+'um': edge_r/nominal_r,
            'reference_edge_r_'+tag+'um': edge_r,
            'relative_r_error_'+tag+'um': r/nominal_r-1,
        })
        assert abs((r/edge_r)*(edge_r/nominal_r)*nominal_r-r) <= 1e-12*max(1,r)
    return row if 'r_8um' in row else None


def run(fixture, baseline_csv, output):
    assert not output.exists()
    rows = []
    old = {(int(r['channel']),int(r['pixel']),int(r['level']),int(r['segment'])):float(r['r'])
           for r in csv.DictReader(baseline_csv.open())}
    with warnings.catch_warnings(), h5py.File(fixture, 'r') as f:
        warnings.simplefilter('error', IntegrationWarning)
        refs = f['F/groups'][()].ravel()
        for group, ch in [(1,9),(2,23)]:
            g = f[refs[ch-1]]
            pin = g['P3/p3inA'][()].transpose(2,1,0)
            ids = g['P3/seg4ids'][()].T
            lut = g['C/LUT9'][()].transpose(2,1,0)
            table = g['C/sel_map'][()].T
            for pixel, ref in enumerate(g['tasks'][()].ravel()):
                task = f[ref]
                if not task['ok'][()].item():
                    continue
                atm = task['atm'][()].T
                for level in range(1,60):
                    p = pin[pixel,level]
                    if p[1] <= 0 or p[2] <= 0:
                        continue
                    hs = selected_ids(atm[level,2],p[3],p[4],ids[level,pixel],table)
                    for s in [2,4]:
                        h = hs[s]
                        row = audit_layer(p,s,lut[:,:,h-1] if h else None)
                        if row is None:
                            continue
                        row.update(group=group,channel=ch,pixel=pixel+1,level=level+1,
                                   fov=int(task['fv'][()].item()),line=int(task['li'][()].item()),
                                   segment=s,habit_id=h,saved_seg4_id=int(ids[level,pixel]))
                        row['baseline_r_abs_difference'] = abs(row['r_8um']-old[(ch,pixel+1,level+1,s)])
                        assert row['baseline_r_abs_difference'] <= 1e-12
                        rows.append(row)
    assert rows
    expected_keys={k for k in old if k[0] in (9,23) and k[3] in (2,4)}
    actual_keys={(r['channel'],r['pixel'],r['level'],r['segment']) for r in rows}
    assert actual_keys==expected_keys,'Missing baseline layers in decomposition'
    summary = dict(scope='three_frozen_columns_two_geometries_not_full_scene',
                   fixture=str(fixture),rows=len(rows),rt_calls=0,workers_started=0,
                   fixed_saved_ids=True,default_changed=False,segments={},
                   baseline_keys_complete=True,
                   reference_quad_relative_tolerances=[1e-8,1e-10],
                   diagnostic_reference_convergence_requirement=1e-6)
    for s in [2,4]:
        rr = [r for r in rows if r['segment']==s]
        summary['segments'][str(s)] = dict(rows=len(rr),
            r8_min=min(r['r_8um'] for r in rr),r8_max=max(r['r_8um'] for r in rr),
            reference_r_min=min(r['reference_r'] for r in rr),reference_r_max=max(r['reference_r'] for r in rr),
            r8_flagged=int(sum(abs(r['r_8um']-1)>.2 for r in rr)),
            reference_flagged=int(sum(abs(r['reference_r']-1)>.2 for r in rr)),
            flag_changed_rows=int(sum((abs(r['reference_r']-1)>.2)!=(abs(r['r_8um']-1)>.2) for r in rr)),
            max_relative_r_error={str(dd):max(abs(r['relative_r_error_'+str(dd)+'um']) for r in rr
                                                if 'r_'+str(dd)+'um' in r) for dd in [8,4,2]},
            max_global_edge_effect=max(abs(r['global_window_edge_factor_8um']-1) for r in rr),
            max_segment_tail_fraction=max(r['P3_segment_mass_outside_nominal_fraction'] for r in rr))
        summary['segments'][str(s)]['habits']=[dict(habit_id=h,rows=len(hh),
            reference_r_min=min(r['reference_r'] for r in hh),
            reference_r_max=max(r['reference_r'] for r in hh),
            reference_r_median=float(np.median([r['reference_r'] for r in hh])),
            reference_flagged=int(sum(abs(r['reference_r']-1)>.2 for r in hh)))
            for h in sorted({r['habit_id'] for r in rr})
            for hh in [[r for r in rr if r['habit_id']==h]]]
    summary['max_baseline_r_abs_difference']=max(r['baseline_r_abs_difference'] for r in rows)
    summary['max_reference_relative_change']=max(r['reference_relative_change'] for r in rows)
    summary['max_reference_error_estimate']=max(r['reference_error_estimate'] for r in rows)
    summary['decomposition']='r_grid=(r_grid/r_reference_actual_edges)*(r_reference_actual_edges/r_reference_nominal)*r_reference_nominal'
    summary['limits']='Mass diagnostics only; no new optical or brightness results. Fixed-ID m(D) mismatch and LUT support remain in reference_r.'
    summary['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    encoded=json.dumps(summary,indent=2)
    output.mkdir(parents=True,exist_ok=False)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (output/'layers.csv').open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    (output/'summary.json').write_text(encoded)
    print(encoded)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['fixture','baseline_csv','output']:
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    run(a.fixture,a.baseline_csv,a.output)
