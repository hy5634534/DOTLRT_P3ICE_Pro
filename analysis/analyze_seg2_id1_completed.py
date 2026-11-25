"""Postcheck completed seg2-ID1 outputs using the unchanged h definition."""
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path

import numpy as np

from compare_liquid_scene import load
from compare_tb_h import histfit


def sha(file):
    h = hashlib.sha256()
    with Path(file).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def analyze(root):
    target = root/'postcheck.json'
    assert not target.exists()
    state = json.loads((root/'status.json').read_text())
    metrics = json.loads((root/'metrics.json').read_text())
    assert state['status'] == 'complete' and state['matlab_exit_code'] == 0
    baseline, candidate = Path(state['baseline']), Path(state['candidate'])
    assert sha(candidate) == state['candidate_sha256']
    assert sha(baseline) == state['source_sha256'][str(baseline)]
    a, b = load(baseline), load(candidate)
    assert a['input_identity'] == b['input_identity']
    with (root/'channels.csv').open() as stream:
        scores = {(r['stage'], int(r['channel']), r['model']): r for r in csv.DictReader(stream)}
    rows = []
    for stage, field, valid in [('final', 'tb', 'valid'), ('raw', 'raw', 'raw_valid')]:
        assert np.array_equal(a[valid], b[valid])
        for ch in [9, 10, *range(19, 27)]:
            mask = a[valid][ch-1] & np.isfinite(a[field][ch-1]) & np.isfinite(b[field][ch-1]) & np.isfinite(a['obs'][ch-1])
            obs, before, after = (x[mask] for x in (a['obs'][ch-1], a[field][ch-1], b[field][ch-1]))
            delta = after-before
            h0, no, n0 = histfit(obs, before)
            h1, _, n1 = histfit(obs, after)
            assert abs(h0-float(scores[stage, ch, 'Control']['h'])) <= 1e-12
            assert abs(h1-float(scores[stage, ch, 'Seg2ID1']['h'])) <= 1e-12
            floor = lambda n: np.where(n > 0, n, .1)
            contributions = (np.abs(np.log10(floor(n1)/floor(no))) -
                             np.abs(np.log10(floor(n0)/floor(no))))/np.count_nonzero(no)
            assert abs(contributions.sum()-(h1-h0)) <= 1e-12
            bins = []
            for j in sorted(range(400), key=lambda k: abs(contributions[k]), reverse=True)[:10]:
                bins.append(dict(lower_K=j, upper_K=j+1, observed_count=int(no[j]),
                    control_count=int(n0[j]), candidate_count=int(n1[j]), delta_h=float(contributions[j])))
            rows.append(dict(stage=stage, channel=ch, n=len(obs), h_control=h0, h_candidate=h1,
                delta_h=h1-h0, min_delta_K=float(delta.min()), max_delta_K=float(delta.max()),
                median_delta_K=float(np.median(delta)), p99_abs_delta_K=float(np.percentile(abs(delta), 99)),
                changed_1K_histogram_bin_count=int(np.count_nonzero(n0 != n1)),
                largest_absolute_h_bin_changes=bins))
    ref, alt = metrics['models']['Control'], metrics['models']['Seg2ID1']
    report = dict(status='completed_result_postcheck_passed', new_rt_calls=0,
        candidate_sha256=state['candidate_sha256'], baseline_sha256=state['source_sha256'][str(baseline)],
        completed_utc=state['updated_utc'], elapsed_seconds=(datetime.fromisoformat(state['updated_utc'])-
            datetime.fromisoformat(state['started_utc'])).total_seconds(),
        mean_h_control=ref['mean_h_high'], mean_h_candidate=alt['mean_h_high'],
        mean_h_difference=alt['mean_h_high']-ref['mean_h_high'],
        mean_h_relative_change_percent=100*(alt['mean_h_high']/ref['mean_h_high']-1),
        cold_pass_count=alt['cold_pass_count'], low_valid_TB_bitwise_identical=metrics['low_valid_TB_bitwise_identical'],
        rows=rows, decision='Keep original G16 seg2 mapping; joint acceptance failed; do not schedule independent scene for this candidate.',
        limits=['Histogram-bin attribution describes distribution fit, not spatial error or a causal RT decomposition.',
                'Replacement changes habit optics and normalization together; brightness differences are not r-only effects.',
                'No retuning, threshold change, new RT, default switch or independent-scene evaluation.'])
    with target.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print('POSTCHECK_PASS candidate_and_baseline_SHA256=match h_replay<=1e-12 bin_contribution_sum<=1e-12 new_RT=0')
    print('MEAN_H',report['mean_h_control'],report['mean_h_candidate'],'change_percent',report['mean_h_relative_change_percent'])
    for r in rows:
        if r['stage'] == 'final':
            print('CHANNEL',r['channel'],'delta_h',r['delta_h'],'delta_TB_range',r['min_delta_K'],r['max_delta_K'],
                  'largest_h_bin',r['largest_absolute_h_bin_changes'][0])


if __name__ == '__main__':
    analyze(Path(__file__).resolve().parents[1]/'results/seg2_id1_full_20261114_v1')
