"""绘制已有完整场景；不运行RT，不改写输入，只生成JPG。"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_name] = '1'

from pathlib import Path
import sys
import time
import h5py
import numpy as np
import netCDF4
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay
from PIL import Image

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / 'data/snow_sea'
sys.path.insert(0, str(ROOT / 'analysis'))
from observation_metrics import comparison_metrics


def string(ds):
    return ''.join(chr(int(x)) for x in ds[()].ravel())


def limits(a):
    a = np.asarray(a)
    a = a[np.isfinite(a)]
    if not a.size:
        return (0, 1)
    lo, hi = float(a.min()), float(a.max())
    return (lo, hi) if hi > lo else (lo, lo + 1)


def panel(ax, lon, lat, values, title, clim, unit):
    good = np.isfinite(lon) & np.isfinite(lat)
    assert good.all(), 'Nonfinite scan coordinates'
    def corners(a):
        # Curved satellite scans require explicit cell corners.
        p = np.pad(a, 1, mode='edge')
        p[0, 1:-1] = 2*a[0] - a[1]
        p[-1, 1:-1] = 2*a[-1] - a[-2]
        p[:, 0] = 2*p[:, 1] - p[:, 2]
        p[:, -1] = 2*p[:, -2] - p[:, -3]
        return .25*(p[:-1, :-1]+p[1:, :-1]+p[:-1, 1:]+p[1:, 1:])
    image = ax.pcolormesh(corners(lon), corners(lat), np.ma.masked_invalid(values), shading='flat',
                          cmap='jet', vmin=clim[0], vmax=clim[1], rasterized=True)
    midlat = np.mean(lat)
    ax.set_aspect(1 / max(.1, np.cos(np.deg2rad(midlat))))
    ax.set_xlabel('Longitude (deg E)')
    ax.set_ylabel('Latitude (deg N)')
    ax.set_title(title, fontsize=11)
    ax.grid(alpha=.25)
    plt.colorbar(image, ax=ax, pad=.025, shrink=.85, label=unit)


def save_jpg(fig, path):
    # Never overwrite historical figures.
    if path.exists():
        plt.close(fig)
        return
    tmp = path.with_name(path.stem + '.writing.jpg')
    fig.savefig(tmp, dpi=170, format='jpg', facecolor='white')
    plt.close(fig)
    with Image.open(tmp) as im:
        im.verify()
    tmp.replace(path)


def ice_columns(wrf, lon, lat):
    """Native WRF layer integrals, then horizontal interpolation to S2.

    Q variables are per dry-air mass. QIR is part of QICE, not additive.
    This diagnostic has no additional footprint convolution.
    """
    with netCDF4.Dataset(wrf) as n:
        def read(name):
            return np.ma.filled(n[name][0], np.nan).astype(np.float64)
        p = read('P') + read('PB')
        tk = (read('T') + 300) * (p / 100000) ** (287 / 1004.5)
        rho_dry = p / (287 * tk * (1 + read('QVAPOR') / .622))
        z = (read('PH') + read('PHB')) / 9.81
        dz = np.diff(z, axis=0)
        assert np.all(dz > 0), 'WRF layer thickness must be positive'
        weight = rho_dry * dz
        assert np.all(np.isfinite(weight)) and np.all(weight > 0)
        x, y = read('XLONG'), read('XLAT')
        tri = Delaunay(np.column_stack((x.ravel(), y.ravel())))
        output = []
        for name in ('QICE', 'QNICE', 'QIR', 'QIB'):
            field = read(name)
            assert field.shape == weight.shape
            column = np.sum(field * weight, axis=0)
            mapped = LinearNDInterpolator(tri, column.ravel(), fill_value=np.nan)(lon, lat)
            assert mapped.shape == lon.shape and np.isfinite(mapped).any()
            output.append(mapped)
        finite = np.isfinite(output[0]) & np.isfinite(output[2])
        assert np.all(output[2][finite] <= output[0][finite] + 1e-10), 'QIR exceeds QICE'
        return output


def plot_scene(product):
    started = time.monotonic()
    before = product.stat()
    folder = product.parent
    out = folder / 'TA_TB'
    out.mkdir(exist_ok=True)
    with h5py.File(product, 'r') as f:
        assert int(f['meta_out/nfail'][()].ravel()[0]) == 0
        assert f['TbMap'].shape[0] == 26
        channels = f['freeze/channels']
        for ch in range(26):
            path = out / ('CH%02d_TA_TB.jpg' % (ch + 1))
            if path.exists():
                continue
            group = 'imag' if ch < 10 else 'sound'
            lon, lat = f['Long_MWRI_' + group][()], f['Lat_MWRI_' + group][()]
            obs = f['TA_MWRI_' + group][ch if ch < 10 else ch - 10].astype(float)
            sim = f['TbMap'][ch].astype(float)
            valid = f['valid_mask'][ch].astype(bool)
            stats = comparison_metrics(obs, sim, valid)
            paired = valid & np.isfinite(obs) & np.isfinite(sim)
            obs[~paired] = np.nan
            sim[~paired] = np.nan
            assert obs.shape == sim.shape == lon.shape
            freq = f[channels['freqs'][ch, 0]][()].ravel()
            pol = string(f[channels['polarization'][ch, 0]])
            label = '/'.join('%.5g' % v for v in freq) + ' GHz ' + pol
            fig, axes = plt.subplots(1, 3, figsize=(19, 7), constrained_layout=True)
            cl = limits(np.concatenate((obs.ravel(), sim.ravel())))
            panel(axes[0], lon, lat, obs, 'Observation', cl, 'K')
            panel(axes[1], lon, lat, sim, 'Simulation (saved final TbMap)', cl, 'K')
            delta = obs - sim
            bound = max(abs(x) for x in limits(delta)) or 1
            panel(axes[2], lon, lat, delta, 'O - B', (-bound, bound), 'K')
            rmse = 'N/A' if stats['RMSE_K'] is None else '%.3f K' % stats['RMSE_K']
            h = 'N/A' if stats['h'] is None else '%.4f' % stats['h']
            fig.suptitle('%s | CH%02d %s\nRMSE=%s | h=%s | paired N=%d' %
                         (folder.name, ch+1, label, rmse, h, stats['paired_count']), fontsize=14)
            save_jpg(fig, path)
        path = folder / 'P3_Atmos.jpg'
        if not path.exists():
            wrf = Path(string(f['freeze/inputs/wrf']))
            assert wrf.is_file(), str(wrf)
            lon, lat = f['Long_MWRI_sound'][()], f['Lat_MWRI_sound'][()]
            fields = ice_columns(wrf, lon, lat)
            fig, axes = plt.subplots(2, 2, figsize=(14, 12), constrained_layout=True)
            for ax, values, name, unit in zip(axes.ravel(), fields,
                    ('QICE: total ice mass path', 'QNICE: ice number path',
                     'QIR: rime mass path (part of QICE)', 'QIB: rime volume path'),
                    ('kg m$^{-2}$', 'm$^{-2}$', 'kg m$^{-2}$', 'm$^3$ m$^{-2}$')):
                panel(ax, lon, lat, values, name, limits(values), unit)
            fig.suptitle(folder.name + '\nNative WRF full-column integrals mapped to S2 sounder swath\n'
                         'sum(q * dry-air density * layer thickness); no footprint convolution', fontsize=13)
            save_jpg(fig, path)
    after = product.stat()
    assert (before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns)
    assert len(list(out.glob('CH??_TA_TB.jpg'))) == 26
    print('SCENE_PASS', folder.name, 'JPG=27 seconds=%.1f' % (time.monotonic()-started), flush=True)


if __name__ == '__main__':
    os.nice(10)
    cpus = sorted(os.sched_getaffinity(0))
    os.sched_setaffinity(0, set(cpus[:2]))
    products = sorted(DATA.glob('*/DOTLRT_TB_*_MPH_G16.mat'))
    if len(sys.argv) > 1:
        products = [p for p in products if p.parent.name == sys.argv[1]]
    assert products, 'No completed scene products'
    print('FROZEN_PRODUCT_COUNT', len(products), 'RT=0', flush=True)
    failures = []
    for product in products:
        try:
            plot_scene(product)
        except Exception as error:
            import traceback
            traceback.print_exc()
            failures.append(product.parent.name)
    print('SUMMARY scenes=%d failed=%d RT=0' % (len(products), len(failures)), flush=True)
    sys.exit(bool(failures))
