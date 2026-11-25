"""Redraw only S2 ice-column JPGs from enriched P3 MATs. No WRF/RT access."""
import os
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
from pathlib import Path
import json
import shutil
import sys
import h5py
from PIL import Image

R = Path(__file__).resolve().parent
P = R.parent.parent
sys.path.insert(0, str(P))
from Plot_Completed_SeaLand import plt, panel, limits, save_jpg, string

os.nice(10)
os.sched_setaffinity(0, set(sorted(os.sched_getaffinity(0))[:2]))
manifest = json.loads((P / 'logs/p3_atmos_selfcontained_20261125/manifest.json').read_text())
assert len(manifest) == 15
for item in manifest:
    folder = Path(item['product']).parent
    cache = folder / ('P3_Atmos_' + item['scene'] + '.mat')
    before = cache.stat()
    with h5py.File(cache, 'r') as f:
        assert string(f['P3_metadata/schema']) == 'p3_atmos_selfcontained_v2'
        lat, lon = f['Lat_sound'][()], f['Long_sound'][()]
        fields = [f[name + '_column_raw_sound'][()] for name in ('QICE', 'QNICE', 'QIR', 'QIB')]
    fig, axes = plt.subplots(2, 2, figsize=(14, 12), constrained_layout=True)
    for ax, field, title, unit in zip(axes.ravel(), fields,
            ('QICE: total ice mass path', 'QNICE: ice number path',
             'QIR: rime mass path (part of QICE)', 'QIB: rime volume path'),
            ('kg m$^{-2}$', 'particles m$^{-2}$', 'kg m$^{-2}$', 'm$^3$ m$^{-2}$')):
        assert field.shape == lat.shape == lon.shape
        panel(ax, lon, lat, field, title, limits(field), unit)
    fig.suptitle(item['scene'] + '\nFull-column integrals from P3_Atmos MAT only, S2 sounder swath\n'
                 'sum(q_raw * dry-air density * layer thickness); no footprint convolution', fontsize=13)
    target = folder / 'P3_Atmos.jpg'
    staged = folder / 'P3_Atmos.redraw.jpg'
    assert not staged.exists(), 'Unexpected staged image; preserve it for inspection'
    save_jpg(fig, staged)
    if target.exists():
        backup = R / 'before' / item['scene']
        backup.mkdir(parents=True, exist_ok=True)
        if not (backup / target.name).exists():
            shutil.copy2(target, backup / target.name)
    staged.replace(target)
    with Image.open(target) as im:
        assert im.format == 'JPEG'
        im.verify()
    after = cache.stat()
    assert (before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns)
    print('JPG_PASS', item['scene'], 'MAT_unchanged=1 WRF=0 RT=0', flush=True)
print('PASS scenes=15 JPG=15 WRF=0 RT=0', flush=True)
