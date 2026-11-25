"""Independent on-disk cache checks; reads MAT files only, no WRF or RT."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
from pathlib import Path
import hashlib
import json
import h5py
import numpy as np

R = Path(__file__).resolve().parent
P = R.parent.parent
manifest = json.loads((R / 'manifest.json').read_text())
assert json.loads((R / 'status.json').read_text())['status'] == 'complete'
results = []
for item in manifest:
    cache = Path(item['product']).parent / ('P3_Atmos_' + item['scene'] + '.mat')
    backup = R / 'before' / item['scene'] / cache.name
    with h5py.File(cache, 'r') as new, h5py.File(backup, 'r') as old:
        def text(dataset):
            return ''.join(chr(int(v)) for v in dataset[()].ravel())
        with h5py.File(item['product'], 'r') as tb:
            assets = tb['freeze/asset_hashes'][()]
            expected = [text(tb[assets[1, k]]) for k in range(assets.shape[1])
                        if text(tb[assets[0, k]]) == item['wrf']]
            assert len(expected) == 1, 'WRF absent from frozen input identities'
            assert text(new['P3_metadata/wrf_md5']) == expected[0], 'WRF differs from original RT input'
        # Include NaN bit patterns in the preservation check.
        for name in old.keys():
            if name == '#refs#':
                continue
            a, b = old[name], new[name]
            assert a.shape == b.shape and a.dtype == b.dtype
            if a.ndim == 3:
                for start in range(0, a.shape[0], 8):
                    sl = slice(start, start + 8)
                    assert a[sl].tobytes() == b[sl].tobytes(), name
            else:
                assert a[()].tobytes() == b[()].tobytes(), name
        relative = {}
        for group in ['imag', 'sound']:
            rho, dz = new['rho_dry_' + group][()], new['dz_' + group][()]
            z, zi = new['z_msl_' + group][()], new['z_interfaces_msl_' + group][()]
            assert rho.shape == dz.shape == z.shape and rho.shape[0] == 59
            assert zi.shape[0] == 60
            np.testing.assert_equal(dz, np.diff(zi, axis=0))
            np.testing.assert_equal(z, .5 * (zi[:-1] + zi[1:]))
            for field in ['QICE', 'QNICE', 'QIR', 'QIB']:
                q = new[field + '_raw_' + group][()]
                actual = np.sum(q * rho * dz, axis=0)
                expected = new[field + '_column_raw_' + group][()]
                np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=0, equal_nan=True)
                finite = np.isfinite(expected)
                delta = np.abs(actual[finite] - expected[finite])
                relative[group + '_' + field] = float(np.max(delta / np.maximum(np.abs(expected[finite]), np.finfo(float).tiny)))
        results.append(dict(scene=item['scene'], original_fields_bitwise_equal=True, WRF_matches_frozen_RT_input=True,
                            stored_only_integral_relative_errors=relative))
    print('CACHE_DISK_PASS', item['scene'], flush=True)

source_hashes = {}
for name in ['DOTLRT_FY3G_MWRI_Main_SeaLand.m', 'Plot_Completed_SeaLand.py',
             'functions/sealand/p3_atmos_enrich.m']:
    source_hashes[name] = hashlib.sha256((P / name).read_bytes()).hexdigest()
report = dict(passed=True, scenes=len(results), RT_calls=0, WRF_opens=0,
              original_fields_bitwise_equal=True, source_sha256=source_hashes, results=results)
(R / 'independent_validation.json').write_text(json.dumps(report, indent=2))
print('INDEPENDENT_PASS scenes=%d preserved_legacy_bits=1 WRF=0 RT=0' % len(results), flush=True)
