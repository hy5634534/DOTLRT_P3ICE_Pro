"""Offline production-grid mass audit. No MEX calls or production changes."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np
from scipy.special import gammainc


def liquid_mass(water, frequency, cloud):
    p = 2 if cloud else 0
    a0 = 1000 / (2 * 213000) if cloud else .223 * water ** .25
    k0 = water / (4 * math.pi / 3 * 1e-3 * a0 ** 4 * 120) if cloud else 16000
    full = 4 * math.pi / 3 * 1e-3 * k0 * a0 ** 4 * math.gamma(p + 4)
    ka = 2 * math.pi * frequency / 300 * a0
    if ka * 11 <= .01:
        return full / water, 1., 0., 'Rayleigh_analytic'
    step = .05 / min(max(ka, 1.), 8.)
    lower, upper = step, 50. if cloud else 11.
    panels = int((upper - lower) / step + 1.5)
    x = np.linspace(lower, upper, panels + 1)
    fraction = np.trapz(x ** (p + 3) * np.exp(-x), x) / math.gamma(p + 4)
    interval = gammainc(p + 4, upper) - gammainc(p + 4, lower)
    return full / water, float(fraction), float(fraction - interval), 'Mie_trapezoid'


def ice_regime(fr, rho):
    """Native P3 regime constants, shared only by offline diagnostics."""
    cs, ds = .0121, 1.9
    dth = (math.pi * 900 / (6 * cs)) ** (1 / (ds - 3))
    if fr <= 0:
        dgr = dcr = 1e6
        cgp, csr, dsr = rho * math.pi / 6, cs, ds
    elif fr >= 1:
        cgp = rho * math.pi / 6
        dgr, dcr = (cs / cgp) ** (1 / (3 - ds)), 1e6
        csr, dsr = cgp, 3
    else:
        cgp = rho * math.pi / 6
        for _ in range(200):
            a = (cs / cgp) ** (1 / (3 - ds))
            b = (cs / (1 - fr) / cgp) ** (1 / (3 - ds))
            dep = 6 * cs / (math.pi * (ds - 2)) * (b ** (ds - 2) - a ** (ds - 2)) / (b - a)
            new = math.pi / 6 * (rho * fr + dep * (1 - fr))
            if abs((new - cgp) / new) < .01:
                cgp = new
                break
            cgp = new
        dgr = (cs / cgp) ** (1 / (3 - ds))
        dcr = (cs / (1 - fr) / cgp) ** (1 / (3 - ds))
        csr, dsr = cs / (1 - fr), ds
    return dth, dgr, dcr, cgp, csr, dsr


def ice_grid(pin, dd=8e-6):
    mu, lam, n0, fr, rho = pin
    assert lam > 0 and n0 > 0 and dd > 0
    cs, ds = .0121, 1.9
    dth, dgr, dcr, cgp, csr, dsr = ice_regime(fr, rho)
    dm = (mu + 1) / lam
    lo, hi = max(2e-6, dm / 50), min(.08, dm * 50)
    if hi <= lo:
        hi = lo * 2
    d = (np.arange(max(1, math.ceil(lo / dd)), math.ceil(hi / dd) + 1) - .5) * dd
    seg = np.where(d <= dth, 1, np.where(d <= dgr, 2, np.where(d <= dcr, 3, 4)))
    mass = np.where(seg == 1, math.pi / 6 * 900 * d ** 3,
                    np.where(seg == 2, cs * d ** ds,
                             np.where(seg == 3, cgp * d ** 3, csr * d ** dsr)))
    # Common scaling cancels in r; avoid underflow in sparse PSD tails.
    logw = mu * np.log(d) - lam * d
    weight = np.exp(logw - logw.max())
    return d, seg, mass, weight


def segment_r(d, mass, weight, raw):
    """Match native accumulators: fallback bins enter both mass sums."""
    mh = mass.copy()
    covered = np.zeros(len(d), dtype=bool)
    if raw is not None:
        raw = raw[raw[:, 0] > 0]
        assert len(raw) >= 2 and np.all(np.diff(raw[:, 0]) > 0)
        covered = (d >= raw[0, 0]) & (d <= raw[-1, 0])
        dveq = np.interp(np.log10(d[covered]), np.log10(raw[:, 0]), raw[:, 1])
        mh[covered] = 917 * math.pi / 6 * dveq ** 3
    total = np.sum(mass * weight)
    if total == 0:
        return 1., 0.
    return float(total / np.sum(mh * weight)), float(np.sum(mass[covered] * weight[covered]) / total)


def selected_ids(temp, fr, rho, saved, table):
    h2 = int(table[0, 7] if temp < table[0, 8] or temp > table[0, 9]
             else table[0, 3] if temp <= table[0, 2] else table[0, 4])
    if fr < table[1, 8] or fr > table[1, 9]:
        h4 = table[1, 7]
    elif fr < table[1, 2]:
        h4 = table[1, 3]
    elif fr < table[1, 4]:
        h4 = table[1, 5]
    else:
        h4 = table[1, 6] if rho >= table[1, 10] else table[1, 5]
    return {1: 0, 2: h2, 3: 0, 4: int(saved if saved > 0 else h4)}


def run(fixture, output):
    output.mkdir(parents=True, exist_ok=False)
    ice, liquid = [], []
    with h5py.File(fixture, 'r') as f:
        groups = f['F/groups'][()].ravel()
        for ch, ref in enumerate(groups, 1):
            g = f[ref]
            tasks = g['tasks'][()].ravel()
            frequencies = g['C/frs'][()].ravel()
            for pixel, tref in enumerate(tasks):
                t = f[tref]
                if not t['ok'][()].item():
                    continue
                atm = t['atm'][()].T
                for freq in frequencies:
                    for level in range(1, 60):
                        for cloud, col in [(False, 5), (True, 4)]:
                            water = float(atm[level, col])
                            if water <= 0:
                                continue
                            full, fraction, quadrature_error, method = liquid_mass(water, freq, cloud)
                            liquid.append(dict(channel=ch, pixel=pixel + 1, level=level + 1,
                                frequency_GHz=float(freq), species='cloud' if cloud else 'rain',
                                target_gm3=water, analytic_over_target=full,
                                grid_over_analytic=fraction, grid_over_target=full * fraction,
                                mass_loss_percent=100 * (1 - full * fraction),
                                quadrature_relative_error=quadrature_error, method=method))
                if not ('p3inA' in g['P3'] and g['P3/p3inA'].size):
                    continue
                # Low-HG groups can carry PSD metadata but do not use it in RT.
                path = ''.join(chr(int(x)) for x in g['C/path'][()].ravel())
                if path == 'HG':
                    continue
                pin = g['P3/p3inA'][()].transpose(2, 1, 0)[pixel]
                ids = g['P3/seg4ids'][()].T[:, pixel]
                lut = g['C/LUT9'][()].transpose(2, 1, 0)
                table = g['C/sel_map'][()].T
                for level in range(1, 60):
                    if pin[level, 1] <= 0 or pin[level, 2] <= 0:
                        continue
                    d, seg, mass, weight = ice_grid(pin[level])
                    hs = selected_ids(atm[level, 2], pin[level, 3], pin[level, 4], ids[level], table)
                    for s in range(1, 5):
                        mask = seg == s
                        if not mask.any():
                            continue
                        dd, mm, ww = d[mask], mass[mask], weight[mask]
                        h = hs[s]
                        r, coverage = segment_r(dd, mm, ww, lut[:, :, h - 1] if h else None)
                        assert math.isfinite(r) and r > 0
                        ice.append(dict(channel=ch, pixel=pixel + 1, level=level + 1,
                            segment=s, habit_id=h, saved_seg4_id=int(ids[level]), r=r,
                            flagged=abs(r - 1) > .2,
                            coverage_mass_fraction=coverage,
                            temperature_K=float(atm[level, 2])))
    summary = dict(scope='saved_three_columns_not_full_scene', fixture=str(fixture),
                   rt_calls=0, default_changed=False, ice={}, liquid={})
    for s in range(1, 5):
        rows = [r for r in ice if r['segment'] == s]
        rs = [r['r'] for r in rows]
        summary['ice'][str(s)] = dict(rows=len(rows), min_r=min(rs) if rs else None,
            max_r=max(rs) if rs else None, flagged_rows=sum(r['flagged'] for r in rows))
    for species in ['rain', 'cloud']:
        rows = [r for r in liquid if r['species'] == species]
        summary['liquid'][species] = dict(rows=len(rows),
            min_mass_loss_percent=min(r['mass_loss_percent'] for r in rows),
            max_mass_loss_percent=max(r['mass_loss_percent'] for r in rows),
            max_abs_quadrature_error=max(abs(r['quadrature_relative_error']) for r in rows),
            min_analytic_over_target=min(r['analytic_over_target'] for r in rows),
            max_analytic_over_target=max(r['analytic_over_target'] for r in rows))
    for name, rows in [('ice', ice), ('liquid', liquid)]:
        with (output / (name + '.csv')).open('x', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    (output / 'summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.fixture, args.output)
