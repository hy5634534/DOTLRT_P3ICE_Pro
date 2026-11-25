"""Saved-result observation comparisons; identical local copies in all three projects.

h follows the existing compare_tb_h.histfit definition. RMSE and h use the
same finite paired samples. Histogram equality does not imply spatial accuracy.
"""
import csv
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np

from compare_tb_h import histfit


H_DEFINITION = {
    'name': 'histogram_fit_h', 'range_K': [0, 400], 'bin_width_K': 1,
    'zero_count': 0.1, 'logarithm_base': 10,
    'formula': 'sum_i abs(log10(sim_count_i / obs_count_i)) / observed_nonempty_bins',
    'denominator': 'Observed nonempty bins before zero replacement',
    'numerator': 'All 400 bins, including simulated-only bins',
    'interpretation': 'Dimensionless; 0 is identical histograms; lower is better. Does not test spatial correspondence.',
}


def comparison_metrics(observed, simulated, mask=None):
    observed, simulated = np.asarray(observed), np.asarray(simulated)
    if observed.shape != simulated.shape:
        raise ValueError('Observation and simulation shapes differ')
    paired = np.isfinite(observed) & np.isfinite(simulated)
    if mask is not None:
        if np.asarray(mask).shape != observed.shape:
            raise ValueError('Mask shape differs')
        paired &= np.asarray(mask, dtype=bool)
    obs, sim = observed[paired], simulated[paired]
    result = dict(paired_count=int(obs.size), OMB_bias_K=None, RMSE_K=None,
                  MAE_K=None, h=None, h_status='no_paired_samples', observed_nonempty_bins=0)
    if not obs.size:
        return result
    error = obs-sim
    result.update(OMB_bias_K=float(error.mean()), RMSE_K=float(np.sqrt(np.mean(error**2))),
                  MAE_K=float(np.mean(np.abs(error))))
    if min(obs.min(), sim.min()) < 0 or max(obs.max(), sim.max()) > 400:
        result['h_status'] = 'outside_fixed_0_400K_range; no tails discarded'
        return result
    value, counts, _ = histfit(obs, sim)
    result.update(h=value, h_status='ok', observed_nonempty_bins=int(np.count_nonzero(counts)))
    return result


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def unavailable(reason):
    value = comparison_metrics(np.array([]), np.array([]))
    value['h_status'] = reason
    return value


def compare_product(product, observation_file=None):
    """Read MATLAB v7.3/HDF5 results only; do not invoke RT or modify products."""
    product = Path(product)
    before = digest(product)
    rows = []
    metadata = dict(product=str(product), product_sha256=before, h_definition=H_DEFINITION,
                    sample_policy='Same finite paired samples for h, RMSE and Bias; no smoothing or bias correction',
                    OMB_definition='observation minus simulation, K', RT_calls=0)
    with h5py.File(product, 'r') as f:
        if 'TA_MWRI_imag' in f:
            metadata.update(kind='Pro', observation_source='Observations embedded in saved product',
                            frequency_policy='Evaluate saved result as-is; no relabeling of historical channel frequencies')
            final, raw = f['TbMap'][()], f['TbMap_raw'][()]
            for ch in range(final.shape[0]):
                obs = f['TA_MWRI_imag' if ch < 10 else 'TA_MWRI_sound'][ch if ch < 10 else ch-10]
                for stage, field, valid_name in [('final', final, 'valid_mask'), ('raw', raw, 'valid_mask_raw')]:
                    row = comparison_metrics(obs, field[ch], f[valid_name][ch].astype(bool))
                    rows.append(dict(channel=ch+1, stage=stage, observation_channel=ch+1, **row))
        elif 'TbMap_RJ_raw' in f:
            import netCDF4
            g = f['geometry']
            source = Path(''.join(chr(int(c)) for c in g['source_file'][()].ravel()))
            indices = g['record_index'][()].ravel().astype(int)-1
            valid = g['valid_model_input'][()].ravel().astype(bool)
            mapping = g['observation_channel_index'][()].ravel().astype(int)
            sim = f['TbMap_RJ_raw'][()][:, 0, :].T
            metadata.update(kind='ISMAR_HF', observation_source=str(source), brightness_convention='RJ, K')
            with netCDF4.Dataset(source, 'r') as nc:
                assert 'rayleigh jeans' in nc['brightness_temperature'].long_name.lower()
                obs = np.ma.filled(nc['brightness_temperature'][indices, :], np.nan)
            for ch, index in enumerate(mapping):
                row = comparison_metrics(obs[:, index-1], sim[:, ch], valid) if index else unavailable('no_matching_ISMAR_channel')
                rows.append(dict(channel=ch+1, stage='raw_RJ', observation_channel=int(index) or None, **row))
        else:
            # HF retains only four product fields. Locate the original S2 slice
            # from the scene scan interval and verify its saved coordinates.
            metadata.update(kind='MWRI_HF', brightness_convention='Saved HF Planck sideband-mean versus calibrated MWRI brightness; no unverified convention conversion', frequency_policy='Strict matching only: HF3 183.31+/-7 V = MWRI26; HF1/2 offsets differ')
            match = re.search(r'_(\d+)to(\d+)', product.name)
            if not match:
                raise ValueError('Cannot identify original scan interval from product name')
            start, stop = map(int, match.groups())
            if observation_file is None:
                files = list(product.parent.glob('*.HDF'))
                if len(files) != 1:
                    raise ValueError('Set OBSERVATION_FILE explicitly: expected one scene HDF')
                observation_file = files[0]
            observation_file = Path(observation_file)
            with h5py.File(observation_file, 'r') as nc:
                for key, original in [('Lat', 'Latitude'), ('Long', 'Longitude')]:
                    np.testing.assert_allclose(f[key][()], nc['S2/Geolocation/'+original][start:stop, :],
                                               rtol=0, atol=1e-6, equal_nan=True)
                d = nc['S2/Data/EARTH_OBSERVE_BT_50_to_183GHz']
                description = bytes(d.attrs['Description']).decode('latin1').replace(' ', '')
                offsets = [float(v) for v in re.findall(r'183\.31[^0-9]*([0-9.]+)V', description)]
                if offsets != [2.0, 3.4, 7.0]:
                    raise ValueError('Unrecognized MWRI 183 GHz channel metadata')
                raw_obs = d[start:stop, :, 15]
                lo, hi = np.asarray(d.attrs['valid_range']).ravel()
                ok = (raw_obs >= lo) & (raw_obs <= hi)
                for fill in np.asarray(d.attrs.get('FillValue', [])).ravel():
                    ok &= raw_obs != fill
                obs = raw_obs.astype(float)*float(np.asarray(d.attrs['Slope']).ravel()[0])
                obs += float(np.asarray(d.attrs['Intercept']).ravel()[0])
                obs[~ok] = np.nan
            metadata['observation_source'] = str(observation_file)
            for ch in range(13):
                for stage, key in [('final', 'TbMap'), ('raw', 'TbMap_raw')]:
                    row = comparison_metrics(obs, f[key][ch]) if ch == 2 else unavailable(
                        'frequency_offset_mismatch' if ch < 2 else 'no_matching_MWRI_channel')
                    rows.append(dict(channel=ch+1, stage=stage, observation_channel=26 if ch == 2 else None, **row))
    assert digest(product) == before, 'Saved brightness temperatures changed'
    metadata['channels'] = rows
    return metadata


def write_comparison(product, project_root, observation_file=None):
    report = compare_product(product, observation_file)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    output = Path(project_root)/'results/observation_metrics'/(Path(product).stem+'_'+stamp)
    output.mkdir(parents=True, exist_ok=False)
    (output/'metrics.json').write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
    with (output/'channels.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(report['channels'][0]))
        writer.writeheader();writer.writerows(report['channels'])
    for row in report['channels']:
        print('CH{channel:02d} {stage}: n={paired_count} RMSE={RMSE_K} K h={h} ({h_status})'.format(**row))
    print('METRICS_PASS RT=0 product_unchanged=1 output='+str(output))
    return output
