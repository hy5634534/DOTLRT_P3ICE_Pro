"""Nine-panel comparison of the four user-specified saved G16 products."""
import argparse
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


def routes(file):
    with h5py.File(file, 'r') as f:
        g = f['meta_out/run_config/routes']
        frequency = [f[r][()].ravel().tolist() for r in g['freqs'][()].ravel()]
        pol = [''.join(chr(int(v)) for v in f[r][()].ravel()) for r in g['polarization'][()].ravel()]
    return frequency, pol


def corners(a):
    # Explicit curvilinear cell corners, keeping the original pixel values.
    p = np.pad(a, 1, mode='edge')
    p[0, 1:-1] = 2 * a[0] - a[1]
    p[-1, 1:-1] = 2 * a[-1] - a[-2]
    p[:, 0] = 2 * p[:, 1] - p[:, 2]
    p[:, -1] = 2 * p[:, -2] - p[:, -3]
    return (p[:-1, :-1] + p[1:, :-1] + p[:-1, 1:] + p[1:, 1:]) / 4


def plot(scene_dir):
    scene_dir = Path(scene_dir).resolve()
    scene = scene_dir.name
    output = scene_dir / 'G16_RainTwoMoment_CloudGamma'
    assert not output.exists(), 'Preserve existing output directory'
    files = {name: scene_dir / (f'DOTLRT_TB_{scene}_MPH_G16' + suffix + '.mat')
             for name, suffix in [('G16', ''), ('RainTwoMoment', '_RainTwoMoment'), ('CloudGamma', '_CloudGamma'),
                                  ('RainTwoMoment_CloudGamma', '_RainTwoMoment_CloudGamma')]}
    obsfile = scene_dir / f'TA_obs_{scene}.mat'
    hashes = {str(f): digest(f) for f in [obsfile, *files.values()]}
    models = {name: load(file) for name, file in files.items()}
    metadata = {name: routes(file) for name, file in files.items()}
    obs = loadmat(obsfile, variable_names=['TA_obs'])['TA_obs'].transpose(2, 1, 0)
    ref = models['CloudGamma']
    assert obs.shape == (26, 100, 492)
    for m in models.values():
        assert np.array_equal(m['obs'], obs, equal_nan=True)
        assert all(np.array_equal(x, y, equal_nan=True) for x, y in zip(m['coordinates'], ref['coordinates']))
    assert metadata['RainTwoMoment'] == metadata['CloudGamma']
    assert metadata['RainTwoMoment_CloudGamma'] == metadata['CloudGamma']
    # Observation channel definitions were verified for the current 10.65-GHz products.
    observed_freqs, observed_pols = metadata['CloudGamma']
    output.mkdir()
    plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'savefig.dpi': 150})
    bins = np.arange(401)
    records = []
    for ch in range(26):
        mask = np.isfinite(obs[ch])
        for m in models.values():
            mask &= m['valid'][ch] & np.isfinite(m['tb'][ch])
        assert mask.any()
        fields = [obs[ch], *[m['tb'][ch] for m in models.values()]]
        arrays = [f[mask] for f in fields]
        low, high = min(a.min() for a in arrays), max(a.max() for a in arrays)
        group = 0 if ch < 10 else 2
        lat, lon = ref['coordinates'][group:group + 2]
        assert np.isfinite(lat).all() and np.isfinite(lon).all()
        lon_edges, lat_edges = corners(lon), corners(lat)
        fig, axes = plt.subplots(2, 5, figsize=(28, 10), constrained_layout=True)
        axes[1, 0].axis('off')
        names = ['Observation', *models]
        for i, (name, field) in enumerate(zip(names, fields)):
            freq = observed_freqs[ch] if i == 0 else metadata[name][0][ch]
            pol = observed_pols[ch] if i == 0 else metadata[name][1][ch]
            freq_label = ' / '.join(f'{v:g}' for v in freq)
            ax = axes[0, i]
            im = ax.pcolormesh(lon_edges, lat_edges, np.ma.array(field, mask=~mask), shading='flat',
                               cmap='turbo', vmin=low, vmax=high, rasterized=True)
            ax.set_title(f'{name}\n{freq_label} GHz {pol}')
            ax.set_xlabel('Longitude (degrees E)'); ax.set_ylabel('Latitude (degrees N)')
            ax.set_aspect(1 / np.cos(np.deg2rad(np.mean(lat))))
        fig.colorbar(im, ax=list(axes[0]), label='Brightness temperature (K)', pad=.01, shrink=.85)
        ymax = max(np.histogram(a, bins)[0].max() / a.size for a in arrays) * 1.25
        record = dict(channel=ch + 1, paired_count=int(mask.sum()), image=f'CH{ch + 1:02d}.png', models={})
        for i, (name, m) in enumerate(models.items(), 1):
            ax = axes[1, i]
            ax.hist(obs[ch][mask], bins=bins, density=True, histtype='step', linewidth=1.5, color='black', label='Observation')
            ax.hist(m['tb'][ch][mask], bins=bins, density=True, histtype='step', linewidth=1.5, color='#dc593c', label=name)
            ax.set_xlim(max(0, low - 3), min(400, high + 3)); ax.set_ylim(0, ymax)
            ax.set_xlabel('Brightness temperature (K)'); ax.set_ylabel('Probability density (K$^{-1}$)')
            ax.set_title('Observation vs ' + name); ax.grid(alpha=.2); ax.legend(loc='upper left')
            matched = metadata[name][0][ch] == observed_freqs[ch] and metadata[name][1][ch] == observed_pols[ch]
            if matched:
                metrics = comparison_metrics(obs[ch], m['tb'][ch], mask)
                assert metrics['h_status'] == 'ok'
                text = f"RMSE = {metrics['RMSE_K']:.3f} K\nh = {metrics['h']:.6f}"
            else:
                metrics = dict(RMSE_K=None, h=None, h_status='unavailable_frequency_mismatch')
                text = 'RMSE / h: N/A\nFrequency mismatch'
            ax.text(.98, .97, text, transform=ax.transAxes, ha='right', va='top',
                    bbox=dict(facecolor='white', edgecolor='none', alpha=.85))
            record['models'][name] = dict(frequencies_GHz=metadata[name][0][ch], polarization=metadata[name][1][ch], **metrics)
        fig.suptitle(f'{scene} | CH{ch + 1:02d} | Saved beam-convolved brightness temperatures\n'
                     f'Common valid pixels: {mask.sum():,}; 1 K histogram bins; lower h is better', fontsize=14)
        assert not axes[1, 0].axison and len(axes) == 2 and axes.shape == (2, 5)
        fig.savefig(output / record['image']); plt.close(fig)
        records.append(record)
        print(f'NINE_PANEL_CHANNEL_PASS ch={ch + 1} data_panels=9 blank=row2col1', flush=True)
    for file, value in hashes.items():
        assert digest(file) == value, ('Source changed', file)
    assert len(list(output.glob('CH*.png'))) == 26
    summary = dict(status='complete', image_count=26, layout='2x5; observation/G16/rain/cloud/joint above; blank/four paired histograms below',
                   products={n: str(f) for n, f in files.items()}, observation=str(obsfile), source_sha256=hashes,
                   RT_calls=0, interpolation='No TB resampling; explicit geographic pixel corners for map rendering',
                   masks='Same common finite valid pixels across observation and all four models, per channel',
                   color_scale='Shared per channel across all five maps; full data range, no percentile clipping',
                   h_definition='0..400 K, 1 K bins, zero count0.1, log10, observed nonempty-bin denominator',
                   frequency_policy='Use exact requested products; G16 CH1/2 at10.0GHz are displayed with RMSE/h unavailable against10.65GHz observation',
                   visual_review=False, channels=records)
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('NINE_PANEL_PLOT_PASS figures=26 data_panels=9 source_sha_unchanged=1 RT_calls=0', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('scene_dir', type=Path)
    plot(parser.parse_args().scene_dir)
