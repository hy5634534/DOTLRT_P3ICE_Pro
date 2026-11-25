"""Seven saved layers x G16: mass-only descriptive comparisons, no selection."""
import csv
import hashlib
import json
import math
import re
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat

from audit_psd_mass import ice_grid, segment_r


def curve(d, raw):
    raw = raw[raw[:, 0] > 0]
    assert len(raw) >= 2 and np.all(np.diff(raw[:, 0]) > 0)
    inside = (d >= raw[0, 0]) & (d <= raw[-1, 0])
    mass = np.full(len(d), np.nan)
    slope = mass.copy()
    x = np.log10(raw[:, 0])
    v = np.interp(np.log10(d[inside]), x, raw[:, 1])
    j = np.clip(np.searchsorted(x, np.log10(d[inside]), side='right')-1, 0, len(x)-2)
    mass[inside] = 917 * math.pi / 6 * v**3
    slope[inside] = 3 * (np.diff(raw[:, 1])/np.diff(x))[j] / (math.log(10)*v)
    return mass, slope, inside


def metrics(ratio, weights):
    assert np.all(ratio > 0) and np.all(np.isfinite(ratio)) and weights.sum() > 0
    w = weights / weights.sum()
    logratio = np.log(ratio)
    mean = float(w @ logratio)
    return dict(relative_mass_rms=float(np.sqrt(w @ (ratio-1)**2)),
                log_mass_rms=float(np.sqrt(w @ logratio**2)),
                log_mass_shape_std=float(np.sqrt(w @ (logratio-mean)**2)))


def run(pdir):
    # Identity and constant scaling separate total mismatch from curve shape.
    assert metrics(np.ones(3), np.array([1., 2., 3.])) == dict(
        relative_mass_rms=0., log_mass_rms=0., log_mass_shape_std=0.)
    check = metrics(np.full(3, 2.), np.array([1., 2., 3.]))
    assert abs(check['relative_mass_rms']-1) < 1e-15 and check['log_mass_shape_std'] < 1e-15
    folder = pdir/'results/seg4_fixed_id_optical_20261114_v3'
    target = folder/'G16_mass_curve_comparison.json'
    table = folder/'G16_mass_curve_comparison.csv'
    assert not target.exists() and not table.exists()
    fixedfile = folder/'mass_curve_audit.json'
    fixed = json.loads(fixedfile.read_text())
    assert fixed['layers'] == 7
    catalogfile = pdir/'data/habit_lut_arts34_v1.mat.json'
    catalog = json.loads(catalogfile.read_text())
    familyfile = pdir/'functions/p3_habit_family_ids.m'
    family = familyfile.read_text()
    match = re.search(r"case 'G16',ids=sort\(\[1:9 find\(ismember\(arts_ids,\[([^]]+)\]", family)
    assert match
    additions = [int(x) for x in match[1].split()]
    ids = sorted(set(range(1, 10)) | {i+1 for i, a in enumerate(catalog['arts_ids']) if a in additions})
    assert len(ids) == 16
    inputfile = pdir/'results/seg2_optical_contributions_20261114_v1/diagnostic_inputs.mat'
    q = loadmat(inputfile, simplify_cells=True)
    lutfile = pdir/'data/habit_lut_arts34_v1.mat'
    with h5py.File(lutfile, 'r') as f:
        lut = f['habit_lut'][:, :2, :].transpose(2, 1, 0)
    rows = []
    max_replay = 0.
    for old in fixed['rows']:
        group, fv, li, lev, saved = [old[k] for k in ('group', 'fov', 'line', 'level', 'habit_id')]
        assert saved in ids
        a = q[f'group{group}']
        pixel, = np.flatnonzero((a['fov'] == fv) & (a['line'] == li))
        d, seg, m, w = ice_grid(a['pin'][pixel, lev-1])
        take = seg == 4
        d, m, w = d[take], m[take], w[take]
        weight = m*w
        reference, _, reference_inside = curve(d, lut[:, :, saved-1])
        for h in ids:
            raw = lut[:, :, h-1]
            mh, slope, inside = curve(d, raw)
            r, coverage = segment_r(d, m, w, raw)
            own = metrics(mh[inside]/m[inside], weight[inside])
            common = inside & reference_inside
            common_coverage = float(weight[common].sum()/weight.sum())
            pair = {}
            for label, mass in [('candidate', mh), ('reference', reference)]:
                score = metrics(mass[common]/m[common], weight[common]) if common_coverage else {
                    'relative_mass_rms': None, 'log_mass_rms': None, 'log_mass_shape_std': None}
                pair.update({f'common_{label}_{k}': v for k, v in score.items()})
            if h == saved:
                max_replay = max(max_replay, abs(r-old['r']))
                assert abs(r-old['r']) <= 1e-12 and abs(coverage-old['coverage']) <= 1e-12
                assert math.isclose(own['log_mass_shape_std'], old['mass_weighted_log_mass_ratio_std'], abs_tol=1e-12)
            # Exact native mixed-mass definition, retaining P3 fallback bins.
            hybrid = m.copy()
            hybrid[inside] = mh[inside]
            assert math.isclose(r*float(hybrid @ w), float(m @ w), rel_tol=1e-12)
            rows.append(dict(group=group, fov=fv, line=li, level=lev,
                reference_id=saved, candidate_id=h, arts_id=int(catalog['arts_ids'][h-1]),
                name=catalog['names'][h-1], r=r, coverage=coverage,
                reference_coverage=old['coverage'], common_P3_mass_coverage=common_coverage,
                **own, **pair,
                mass_weighted_slope=float(weight[inside] @ slope[inside]/weight[inside].sum())))
    assert len(rows) == 112 and max_replay <= 1e-12
    # Descriptive comparisons only: no joint score, candidate ranking or new rule.
    comparisons = []
    for old in fixed['rows']:
        rr = [r for r in rows if all(r[k] == old[k] for k in ('group', 'fov', 'line', 'level'))]
        ref, = [r for r in rr if r['candidate_id'] == old['habit_id']]
        alternatives = [r for r in rr if r['candidate_id'] != old['habit_id']
            and r['coverage'] >= old['coverage']
            and abs(r['r']-1) < abs(old['r']-1)
            and r['common_candidate_log_mass_rms'] is not None
            and r['common_candidate_log_mass_rms'] < r['common_reference_log_mass_rms']]
        comparisons.append(dict(group=old['group'], level=old['level'], reference=ref,
            descriptive_alternatives=alternatives))
    report = dict(status='G16_fixed_layer_mass_comparison_complete', rt_calls=0,
        selection_changed=False, physical_rules_changed=False, layers=7, comparisons=112,
        candidate_ids=ids, max_saved_r_replay_abs_error=max_replay,
        metric_self_checks_passed=True, mixed_mass_closure_checked=True,
        definitions=dict(weights='Original P3 mass times unchanged PSD; normalized within each diagnostic interval',
            common='Candidate and saved-reference coverage intersection; no extrapolation',
            descriptive_alternatives='Coverage no lower, |r-1| smaller, common-interval log-mass RMS smaller; illustrative diagnostic only, not a proposed selection rule'),
        by_layer=comparisons,
        source_sha256={str(f.relative_to(pdir)): hashlib.sha256(f.read_bytes()).hexdigest()
                       for f in (fixedfile, familyfile, catalogfile, inputfile, lutfile)},
        limits=['Only seven saved high-contribution layers, not a scene sample.',
                'Mass metrics do not establish habit morphology suitability, optical accuracy, TB or h improvement.',
                'Different coverage can still affect comparisons; paired common coverage is always reported.',
                'No optical integration, RT, candidate replacement or production change.'])
    with table.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with target.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print(f'PASS: 7 x 16 =112 comparisons; saved r replay={max_replay:.3g} <=1e-12; metric self-checks and mass closure pass; RT=0')


if __name__ == '__main__':
    run(Path(__file__).resolve().parents[1])
