"""Fixed saved IDs: same-D mass curves only; no selection, optics or RT."""
import csv
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat

from audit_psd_mass import ice_grid, segment_r


def weighted_quantiles(values, weights, probabilities):
    order = np.argsort(values)
    x, w = values[order], weights[order]
    cumulative = np.cumsum(w) / np.sum(w)
    return np.interp(probabilities, cumulative, x)


def audit(pdir):
    folder = pdir / 'results/seg4_fixed_id_optical_20261114_v3'
    output = folder / 'mass_curve_audit.json'
    assert not output.exists()
    with (folder / 'layer_contributions.csv').open() as stream:
        optics = list(csv.DictReader(stream))
    selected = set()
    for group, channel in ((1, 9), (2, 23), (2, 24), (2, 26)):
        rows = [r for r in optics if (int(r['group']), int(r['channel']),
                int(r['fov']), int(r['line'])) == (group, channel, 268, 34)]
        for metric in ('tau_transport', 'delta_tau_transport_from_r'):
            for r in sorted(rows, key=lambda x: abs(float(x[metric])), reverse=True)[:3]:
                selected.add((group, 268, 34, int(r['level'])))
    source = pdir / 'results/seg2_optical_contributions_20261114_v1/diagnostic_inputs.mat'
    lutfile = pdir / 'data/habit_lut_arts34_v1.mat'
    q = loadmat(source, simplify_cells=True)
    with h5py.File(lutfile, 'r') as f:
        lut = f['habit_lut'][:, :2, :].transpose(2, 1, 0)
    catalog = json.loads((pdir / 'data/habit_lut_arts34_v1.mat.json').read_text())
    result = []
    max_replay = max_derivative_error = 0.
    for group, fov, line, level in sorted(selected):
        a = q[f'group{group}']
        pixel, = np.flatnonzero((a['fov'] == fov) & (a['line'] == line))
        pin = a['pin'][pixel, level - 1]
        d, seg, m, w = ice_grid(pin)
        take = seg == 4
        d, m, w = d[take], m[take], w[take]
        native = [r for r in optics if tuple(int(r[k]) for k in
                  ('group', 'fov', 'line', 'level')) == (group, fov, line, level)]
        h = int(native[0]['habit_id'])
        raw = lut[:, :, h - 1]
        raw = raw[raw[:, 0] > 0]
        r, coverage = segment_r(d, m, w, raw)
        replay = max(abs(r - float(row['r'])) for row in native)
        max_replay = max(max_replay, replay)
        assert replay <= 1e-12
        inside = (d >= raw[0, 0]) & (d <= raw[-1, 0])
        dc, mc, wc = d[inside], m[inside], w[inside]
        x = np.log10(raw[:, 0])
        v = np.interp(np.log10(dc), x, raw[:, 1])
        mh = 917 * math.pi / 6 * v ** 3
        j = np.clip(np.searchsorted(x, np.log10(dc), side='right') - 1, 0, len(x) - 2)
        b = np.diff(raw[:, 1]) / np.diff(x)
        slope = 3 * b[j] / (math.log(10) * v)
        # Independent central differences inside original interpolation panels.
        mid = (x[:-1] + x[1:]) / 2
        eps = np.minimum(np.diff(x) / 100, 1e-6)
        vp = np.interp(mid + eps, x, raw[:, 1])
        vm = np.interp(mid - eps, x, raw[:, 1])
        numerical = 3 * np.log(vp / vm) / (2 * eps * math.log(10))
        analytic = 3 * b / (math.log(10) * np.interp(mid, x, raw[:, 1]))
        derivative_error = float(np.max(np.abs(numerical - analytic)))
        max_derivative_error = max(max_derivative_error, derivative_error)
        assert np.allclose(numerical, analytic, rtol=1e-6, atol=1e-7)
        assert np.allclose(np.diff(np.log(m)) / np.diff(np.log(d)), 1.9, rtol=1e-10)
        weights = mc * wc
        weights /= weights.sum()
        ratio = mh / mc
        logratio = np.log(ratio)
        meanlog = float(weights @ logratio)
        probabilities = [.05, .5, .95]
        sizes = weighted_quantiles(dc, weights, probabilities)
        examples = []
        for probability, size in zip(probabilities, sizes):
            k = int(np.argmin(np.abs(dc - size)))
            examples.append(dict(covered_P3_mass_quantile=probability, D_mm=float(dc[k]*1000),
                P3_mass_kg=float(mc[k]), ARTS_mass_kg=float(mh[k]),
                ARTS_to_P3_mass=float(ratio[k]), ARTS_local_mass_slope=float(slope[k])))
        result.append(dict(group=group, fov=fov, line=line, level=level,
            habit_id=h, arts_id=int(catalog['arts_ids'][h-1]), r=r, coverage=coverage,
            pressure_hPa=float(a['atm'][pixel, level-1, 1]), Frime=float(pin[3]),
            P3_mass_exponent=1.9,
            mass_weighted_mean_ARTS_slope=float(weights @ slope),
            mass_weighted_log_mass_ratio_mean=meanlog,
            mass_weighted_log_mass_ratio_std=float(np.sqrt(weights @ (logratio-meanlog)**2)),
            mass_ratio_P3_mass_weighted_quantiles=weighted_quantiles(ratio, weights, probabilities).tolist(),
            examples=examples))
    report = dict(status='fixed_seg4_mass_curves_complete', rt_calls=0,
        physical_rules_changed=False, selection_changed=False, layers=len(result),
        max_r_replay_abs_error=max_replay, max_derivative_abs_error=max_derivative_error,
        sample_rule='Union of top three transport-depth and absolute r-induced-depth-change layers at fixed FOV268/line34, CH9/23/24/26; no observations',
        definitions=dict(slope='d ln(m_ARTS) / d ln(Dmax), from exact native linear Dveq(log10 Dmax) interpolation',
            weights='P3 mass times unchanged PSD, normalized over ARTS-covered seg4 bins',
            log_ratio_std='Spread after removing the weighted constant log-mass-ratio offset; descriptive only, no acceptance threshold'),
        source_sha256={str(f.relative_to(pdir)): hashlib.sha256(f.read_bytes()).hexdigest()
                       for f in (source, lutfile, folder/'layer_contributions.csv')},
        rows=result,
        limits=['No habit reselection or replacement; original IDs and native fallback unchanged.',
                'Curve shape is not optical or brightness accuracy; no h evaluation.',
                'Covered-bin slope statistics exclude fallback; r replay includes all fallback.'])
    with output.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print(f'PASS: {len(result)} fixed layers; r replay={max_replay:.3g} <=1e-12; analytic slopes verified; RT=0')


if __name__ == '__main__':
    audit(Path(__file__).resolve().parents[1])
