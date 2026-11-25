"""Plot the two saved liquid-PSD experiments; never invoke radiative transfer."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

from compare_liquid_scene import load
from observation_metrics import comparison_metrics, digest


def plot(scene_dir):
    scene_dir = Path(scene_dir).resolve()
    scene = scene_dir.name
    project = Path(__file__).resolve().parents[1]
    names = ['CloudGamma', 'RainTwoMoment']
    files = {name: scene_dir / f'DOTLRT_TB_{scene}_MPH_G16_{name}.mat' for name in names}
    obsfile = scene_dir / f'TA_obs_{scene}.mat'
    checksums = {str(f): digest(f) for f in [obsfile, *files.values()]}
    folders = {name: scene_dir / ('P3G16_' + name) for name in names}
    assert all(not f.exists() for f in folders.values()), 'Preserve existing plot directories'
    models = {name: load(file) for name, file in files.items()}
    obs = loadmat(obsfile, variable_names=['TA_obs'])['TA_obs'].transpose(2, 1, 0)
    reference = models[names[0]]
    assert obs.shape == (26, 100, 492)
    for m in models.values():
        assert np.array_equal(obs, m['obs'], equal_nan=True)
        assert np.array_equal(m['valid'], reference['valid'])
        assert all(np.array_equal(x, y, equal_nan=True) for x, y in zip(m['coordinates'], reference['coordinates']))
    with h5py.File(files[names[0]], 'r') as f:
        routes = f['meta_out/run_config/routes']
        freqs = [f[r][()].ravel().tolist() for r in routes['freqs'][()].ravel()]
        pols = [''.join(chr(int(x)) for x in f[r][()].ravel()) for r in routes['polarization'][()].ravel()]
    # The plots must reproduce the completed full-scene evaluation exactly.
    report = project / 'results/liquid_psd_full_20261106_w32_v1/channels.csv'
    with report.open() as stream:
        expected = {(r['model'], int(r['channel'])): float(r['h'])
                    for r in csv.DictReader(stream) if r['stage'] == 'final'}
    records = {name: [] for name in names}
    for folder in folders.values():
        folder.mkdir()
    plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'savefig.dpi': 150})
    for ch in range(26):
        mask = np.isfinite(obs[ch]) & reference['valid'][ch]
        for m in models.values():
            mask &= np.isfinite(m['tb'][ch])
        assert mask.any()
        group = 0 if ch < 10 else 2
        lat, lon = reference['coordinates'][group:group + 2]
        assert np.isfinite(lat).all() and np.isfinite(lon).all()
        values = [obs[ch][mask], *[m['tb'][ch][mask] for m in models.values()]]
        vmin, vmax = min(a.min() for a in values), max(a.max() for a in values)
        dmax = max(np.max(np.abs(m['tb'][ch][mask] - obs[ch][mask])) for m in models.values())
        dmax = max(float(dmax), 1e-6)
        channel = f"CH{ch + 1:02d} | {' / '.join(f'{v:g}' for v in freqs[ch])} GHz {pols[ch]}"
        for name, m in models.items():
            sim = m['tb'][ch]
            metrics = comparison_metrics(obs[ch], sim, mask)
            assert metrics['h_status'] == 'ok'
            assert abs(metrics['h'] - expected[name, ch + 1]) <= 1e-12
            fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
            for ax, field, title in [(axes[0, 0], obs[ch], 'Observation'),
                                     (axes[0, 1], sim, 'Simulation (beam-convolved)')]:
                im = ax.pcolormesh(lon, lat, np.ma.array(field, mask=~mask), shading='auto',
                                   cmap='turbo', vmin=vmin, vmax=vmax, rasterized=True)
                ax.set_title(title)
                fig.colorbar(im, ax=ax, label='Brightness temperature (K)', pad=.02)
            ax = axes[1, 0]
            im = ax.pcolormesh(lon, lat, np.ma.array(sim - obs[ch], mask=~mask), shading='auto',
                               cmap='RdBu_r', vmin=-dmax, vmax=dmax, rasterized=True)
            ax.set_title('Simulation - observation (spatial diagnostic)')
            fig.colorbar(im, ax=ax, label='Difference (K)', pad=.02)
            for ax in [axes[0, 0], axes[0, 1], axes[1, 0]]:
                ax.set_xlabel('Longitude (degrees E)'); ax.set_ylabel('Latitude (degrees N)')
                ax.set_aspect(1 / np.cos(np.deg2rad(np.mean(lat))))
            ax = axes[1, 1]
            bins = np.arange(401)
            for field, label, color in [(obs[ch], 'Observation', 'black'), (sim, name, '#d95436')]:
                ax.hist(field[mask], bins=bins, density=True, histtype='step', linewidth=1.4,
                        label=label, color=color)
            ax.set_xlim(max(0, vmin - 3), min(400, vmax + 3))
            ax.set_xlabel('Brightness temperature (K)'); ax.set_ylabel('Probability density (K$^{-1}$)')
            ax.set_title(f"h = {metrics['h']:.6f} (lower is better); n = {metrics['paired_count']:,}")
            ax.legend(loc='upper left'); ax.grid(alpha=.2)
            ax.text(.98, .97, f"RMSE = {metrics['RMSE_K']:.3f} K\nBias (obs - sim) = {metrics['OMB_bias_K']:.3f} K",
                    transform=ax.transAxes, ha='right', va='top')
            fig.suptitle(f'{scene} | G16 {name}\n{channel}', fontsize=14)
            file = folders[name] / f'CH{ch + 1:02d}.png'
            assert not file.exists()
            fig.savefig(file); plt.close(fig)
            records[name].append(dict(channel=ch + 1, frequencies_GHz=freqs[ch], polarization=pols[ch],
                                      image=file.name, **metrics))
        print(f'PLOT_CHANNEL_PASS ch={ch + 1} modes=2', flush=True)
    for f, checksum in checksums.items():
        assert digest(f) == checksum, ('Source changed', f)
    for name, folder in folders.items():
        assert len(list(folder.glob('CH*.png'))) == 26
        summary = dict(status='complete', scene=scene, model=name, product=str(files[name]),
                       observation=str(obsfile), source_sha256=checksums, image_count=26, RT_calls=0,
                       simulation='Saved beam-convolved TbMap; no new smoothing or RT',
                       masks='Common finite pairs shared by both models; saved final validity mask',
                       color_scale='Per-channel full data range shared across observations and both models; no percentile clipping',
                       h='Canonical 0..400 K, 1 K bins, zero count 0.1, log10; matches full-scene report within1e-12',
                       visual_review=False, channels=records[name])
        (folder / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('LIQUID_PLOT_PASS images=52 sources_unchanged=1 h_matches_report=1 RT_calls=0', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('scene_dir', type=Path)
    plot(parser.parse_args().scene_dir)
