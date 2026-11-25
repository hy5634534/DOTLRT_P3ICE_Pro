"""Join saved fixed-G16 diagnostics; no optical integration or RT."""
import csv
import hashlib
import json
import math
from pathlib import Path


def summarize(pdir):
    folder = pdir / 'results/seg4_fixed_id_optical_20261114_v3'
    massfile = pdir / 'results/seg4_mass_path_priority_20261114_v1/layers.csv'
    opticsfile = folder / 'layer_contributions.csv'
    target = folder / 'mass_optics_attribution.json'
    assert not target.exists()
    fields = ('group', 'fov', 'line', 'level')
    def key(row):
        return tuple(int(row[k]) for k in fields)
    with massfile.open() as stream:
        mass = {key(r): r for r in csv.DictReader(stream) if int(r['segment']) == 4}
    with opticsfile.open() as stream:
        optics = list(csv.DictReader(stream))
    assert len(mass) == 115 and len(optics) == 608
    seen = set()
    columns = {}
    errors = []
    for r in optics:
        m = mass[key(r)]
        seen.add(key(r))
        assert int(r['habit_id']) == int(m['habit_id'])
        er = abs(float(r['r']) - float(m['r']))
        ec = abs(float(r['fallback_mass_fraction']) + float(m['coverage']) - 1)
        errors.append(max(er, ec))
        assert er <= 1e-12 and ec <= 1e-12
        assert math.isclose(float(m['r']) * float(m['hybrid_mass_before_r_kgm3']),
                            float(m['P3_mass_kgm3']), rel_tol=1e-12)
        row = {k: int(r[k]) for k in (*fields, 'channel', 'habit_id', 'arts_id')}
        for k in ('pressure_hPa', 'r', 'tau_transport', 'delta_tau_transport_from_r',
                  'column_seg4_transport_fraction'):
            row[k] = float(r[k])
        row.update(coverage=float(m['coverage']),
                   hybrid_to_P3_mass_before_r=float(m['hybrid_mass_before_r_kgm3']) / float(m['P3_mass_kgm3']),
                   P3_path_kgm2=float(m['P3_path_kgm2']),
                   effective_number_scale=float(m['r']))
        col = (*key(r)[:3], int(r['channel']))
        columns.setdefault(col, []).append(row)
    assert seen == set(mass)
    result = []
    for col, rr in sorted(columns.items()):
        total = math.fsum(r['tau_transport'] for r in rr)
        enhanced = math.fsum(r['tau_transport'] for r in rr if r['r'] > 1)
        flagged = math.fsum(r['tau_transport'] for r in rr if abs(r['r'] - 1) > .2)
        result.append(dict(column=dict(zip((*fields[:3], 'channel'), col)),
            tau_seg4_transport=total,
            fraction_from_r_above_one=enhanced / total if total else None,
            fraction_from_flagged_layers=flagged / total if total else None,
            top_layers_by_absolute_r_optical_change=sorted(rr,
                key=lambda r: abs(r['delta_tau_transport_from_r']), reverse=True)[:3]))
    report = dict(status='saved_mass_optics_join_complete', rt_calls=0,
        physical_rules_changed=False, layers=115, layer_channel_rows=608,
        max_mass_optics_join_abs_error=max(errors), columns=result,
        source_sha256={str(f.relative_to(pdir)): hashlib.sha256(f.read_bytes()).hexdigest()
                       for f in (massfile, opticsfile)},
        definitions=dict(hybrid_to_P3_mass_before_r='ARTS plus original P3 fallback mass / P3 target mass; equals 1/r',
            effective_number_scale='Interpretation of uniform optical r scaling; stored WRF/P3 number inputs unchanged'),
        limits=['Fixed columns only, not full-scene statistics.',
                'Pre/post-r optics are a decomposition, not two mass-conserving physical experiments.',
                'Optical-depth contribution is not a brightness-temperature sensitivity or h metric.'])
    with target.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print(f'PASS: 115 layers / 608 channel rows joined; max error={max(errors):.3g} <=1e-12; RT=0')


if __name__ == '__main__':
    summarize(Path(__file__).resolve().parents[1])
