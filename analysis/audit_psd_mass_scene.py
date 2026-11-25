"""Whole-scene offline audit using reconstructed inputs and saved G16 IDs."""
import argparse
import csv
import hashlib
import json
import math
import time
from pathlib import Path

import h5py
import numpy as np

from audit_psd_mass import ice_grid, liquid_mass, segment_r, selected_ids


def liquid_rows(water, frequency, cloud):
    """Vectorize constant-grid cases; retain exact native grids for ka>1."""
    water = water[water > 0]
    if not len(water):
        return None
    a0 = 1000 / (2 * 213000) if cloud else .223 * water ** .25
    ka = np.broadcast_to(2 * math.pi * frequency / 300 * a0, water.shape)
    ratio = np.ones(len(water))
    analytic = 1. if cloud else 8 * math.pi * 1e-3 * 16000 * .223 ** 4
    regular = (ka * 11 > .01) & (ka <= 1)
    if regular.any():
        ratio[regular] = liquid_mass(float(water[regular][0]), frequency, cloud)[1]
    for i in np.flatnonzero(ka > 1):
        ratio[i] = liquid_mass(float(water[i]), frequency, cloud)[1]
    loss = 100 * (1 - analytic * ratio)
    assert np.all(np.isfinite(loss))
    return dict(positive_layers=len(water), analytic_over_target=analytic,
                min_mass_loss_percent=float(loss.min()), max_mass_loss_percent=float(loss.max()),
                mean_mass_loss_percent=float(loss.mean()),
                density_weighted_mass_loss_percent=float(np.sum(water * loss) / water.sum()),
                max_quadrature_or_tail_loss_percent=float(100 * (1 - ratio.min())),
                rayleigh_layers=int(np.count_nonzero(ka * 11 <= .01)))


def run(inputs, fixture, product, output):
    started = time.monotonic()
    output.mkdir(parents=True, exist_ok=False)
    report = dict(scene='20240113_1844_1150to1250', scope='whole_scene_saved_G16',
                  rt_calls=0, workers_started=0, default_changed=False,
                  ice_r_flag_threshold=.2, liquid_r_threshold=None,
                  liquid_definition='mass represented on optical grid / input mass; no liquid r applied',
                  product=str(product), fixture=str(fixture), groups=[], liquid=[])
    extrema = []
    with h5py.File(fixture, 'r') as ff, h5py.File(product, 'r') as saved:
        refs = ff['F/groups'][()].ravel()
        mask = saved['valid_mask_raw'][()].transpose(2, 1, 0).astype(bool)
        for group in [1, 2]:
            packet = inputs / ('group%d.mat' % group)
            with h5py.File(packet, 'r') as f:
                atm = f['atm'][()].transpose(2, 1, 0)
                pin = f['pin'][()].transpose(2, 1, 0)
                ids = f['ids'][()].T
                lut = f['lut'][()].transpose(2, 1, 0)
                table = f['sel_map'][()].T
                valid = f['valid'][()].ravel().astype(bool)
                fv = f['fov'][()].ravel().astype(int)
                li = f['line'][()].ravel().astype(int)
                proof = {k:float(f['proof'][k][()].item()) for k in
                         ['sample_atm_abs_error','sample_pin_relative_error','saved_ids_identical']}
            assert atm.shape == (49200, 60, 9) and pin.shape == (49200, 60, 5)
            assert proof['sample_atm_abs_error'] <= 1e-12 and proof['sample_pin_relative_error'] <= 1e-12
            channels = [1,2,3,4,5,6,7,8,9,10] if group == 1 else list(range(11,27))
            for ch in channels:
                pixels = mask[fv - 1, li - 1, ch - 1]
                assert np.all(np.isfinite(atm[pixels, 1:, 4:6]))
                freqs = ff[refs[ch - 1]]['C/frs'][()].ravel()
                for freq in freqs:
                    for cloud, column in [(False, 5), (True, 4)]:
                        stats = liquid_rows(atm[pixels, 1:, column].ravel(), float(freq), cloud)
                        if stats is not None:
                            report['liquid'].append(dict(channel=ch, group=group,
                                frequency_GHz=float(freq), species='cloud' if cloud else 'rain', **stats))
            # r is frequency-independent; count each geometry/layer/segment once.
            high_channels = [9,10] if group == 1 else [23,24,25,26]
            used = valid & np.any(mask[fv - 1, li - 1][:, np.array(high_channels) - 1], axis=1)
            rs = {s:[] for s in range(1,5)}
            mass_total = {s:0. for s in range(1,5)}
            mass_bad = {s:0. for s in range(1,5)}
            habit_counts = {}
            best = {s:[] for s in range(1,5)}
            for pixel in np.flatnonzero(used):
                for level in np.flatnonzero((pin[pixel, :, 1] > 0) & (pin[pixel, :, 2] > 0)):
                    if level == 0:
                        continue
                    p = pin[pixel, level]
                    d, seg, mass, weight = ice_grid(p)
                    hs = selected_ids(atm[pixel, level, 2], p[3], p[4], ids[level, pixel], table)
                    logw = p[0] * np.log(d) - p[1] * d
                    factor = p[2] * math.exp(float(logw.max())) * 8e-6
                    for s in range(1,5):
                        ix = seg == s
                        total = float(np.sum(mass[ix] * weight[ix]))
                        if not ix.any() or total == 0:
                            continue
                        h = hs[s]
                        r, cov = segment_r(d[ix], mass[ix], weight[ix], lut[:, :, h - 1] if h else None)
                        assert math.isfinite(r) and r > 0
                        bad = abs(r - 1) > .2
                        rs[s].append(r)
                        mass_total[s] += total * factor
                        mass_bad[s] += bad * total * factor
                        key = (s,h)
                        n, b = habit_counts.get(key, (0,0))
                        habit_counts[key] = (n + 1, b + int(bad))
                        if len(best[s]) < 10 or abs(r-1) > best[s][-1]['deviation']:
                            best[s].append(dict(group=group, fov=int(fv[pixel]), line=int(li[pixel]),
                                level=int(level+1), segment=s, habit_id=h, r=r,
                                coverage_mass_fraction=cov, segment_mass_kgm3=total*factor,
                                temperature_K=float(atm[pixel,level,2]), deviation=abs(r-1)))
                            best[s].sort(key=lambda x:x['deviation'], reverse=True)
                            best[s] = best[s][:10]
                if (pixel + 1) % 2000 == 0:
                    print('MASS_AUDIT group=%d audited=%d/49200' % (group,pixel+1), flush=True)
            summary = dict(group=group, pixels=49200, high_frequency_used_pixels=int(used.sum()),
                           input_replay=proof, ice={})
            for s in range(1,5):
                vals = np.array(rs[s])
                summary['ice'][str(s)] = dict(active_segment_layers=len(vals), min_r=float(vals.min()),
                    max_r=float(vals.max()), flagged_layers=int(np.count_nonzero(abs(vals-1)>.2)),
                    flagged_fraction=float(np.mean(abs(vals-1)>.2)),
                    r_percentiles=dict(zip(['p1','p50','p99'],map(float,np.percentile(vals,[1,50,99])))),
                    flagged_segment_density_fraction=mass_bad[s]/mass_total[s] if mass_total[s] else None,
                    habits=[dict(habit_id=h, layers=n, flagged_layers=b)
                            for (ss,h),(n,b) in habit_counts.items() if ss==s])
                extrema.extend(best[s])
            report['groups'].append(summary)
            print('MASS_AUDIT_GROUP_PASS group=%d' % group, flush=True)
    report['elapsed_seconds'] = time.monotonic() - started
    report['script_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (output/'summary.json').write_text(json.dumps(report,indent=2))
    for name,rows in [('liquid_channels',report['liquid']),('ice_extremes',extrema)]:
        with (output/(name+'.csv')).open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('MASS_AUDIT_FULL_PASS RT_calls=0 seconds=%.3f' % report['elapsed_seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['inputs','fixture','product','output']:
        p.add_argument(name,type=Path)
    a=p.parse_args()
    run(a.inputs,a.fixture,a.product,a.output)
