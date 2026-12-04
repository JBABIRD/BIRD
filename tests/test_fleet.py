# Fleet-relative suggestions (v0.9.5): baseline from archived runs, outliers, hot-spot fallback, broken analysis.
import importlib.util, os, sys
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('aero', os.path.join(here, '..', 'birdaero', 'aero.py'))
A = importlib.util.module_from_spec(spec); spec.loader.exec_module(A)

def row(f, u, m, w, un, r):
    return dict(FRONT=f, UPPER=u, MIRRORS=m, WHEELS=w, UNDER=un, REAR=r)

ZOOM = {  # share % per area, runs of 4 Dec 2026 (Denza: the run with the right scale)
    'EQS': row(53.7, 17.1, 1.2, 5.7, 2.5, 19.8), 'SU7': row(43.5, 21.9, 1.9, 18.6, 0.2, 13.9),
    'Seal': row(57.4, 18.2, 1.7, 6.4, -3.1, 19.4), 'CLA': row(57.6, 17.3, 1.5, 10.8, -2.7, 15.5),
    'ModelS': row(57.3, 17.7, 1.5, 6.5, -3.7, 20.6), 'Avatr12': row(57.3, 13.2, 1.0, 9.2, 0.2, 19.2),
    'Denza': row(53.4, 16.9, 0.6, 5.8, -3.2, 26.5), 'Maextro': row(55.6, 23.8, 1.7, 5.7, 0.4, 12.8),
    'ID4': row(48.1, 10.5, 1.8, 13.0, 0.4, 26.2), 'Kodiaq': row(41.3, 13.4, 1.3, 19.4, 0.0, 24.5),
    'Polestar2': row(49.5, 14.8, 0.2, 18.0, 1.4, 16.0), 'Taycan': row(58.5, 18.4, 1.2, 10.5, -4.0, 15.5),
    'Ioniq6': row(56.6, 18.0, 2.2, 11.5, -3.3, 15.0)}
BROKEN = row(0, 0, 0, 100, 0, 0)

def recs(d, q='ZOOM'):
    return [dict(case=k, quality=q, engine='FLUIDX3D', time='2026-12-0%d' % (i % 9 + 1),
                 zones={z: dict(share=v) for z, v in s.items()}) for i, (k, s) in enumerate(d.items())]

# 1. a broken analysis (all in WHEELS) is not valid
assert A.valid_shares({k: dict(share=v) for k, v in BROKEN.items()}) is None
assert A.valid_shares({k: dict(share=v) for k, v in ZOOM['Taycan'].items()}) is not None

# 2. baseline from the library excludes the car itself, takes the latest valid run per car and skips broken ones
r = recs(ZOOM) + [dict(case='Denza', quality='ZOOM', engine='FLUIDX3D', time='2026-12-31',
                       zones={z: dict(share=v) for z, v in BROKEN.items()})]
b = A.fleet_baseline(r, 'ZOOM', exclude_case='Taycan')
assert b['source'] == 'library' and b['n'] == 12, b
# the same 13 cars give the shipped numbers (to the rounding used there)
b13 = A.fleet_baseline(recs(ZOOM), 'ZOOM')
for k in A.ZONES:
    assert abs(b13['median'][k] - A.FLEET_DEFAULT['ZOOM']['median'][k]) < 0.06, (k, b13['median'][k])
    assert abs(b13['spread'][k] - A.FLEET_DEFAULT['ZOOM']['spread'][k]) < 0.06, (k, b13['spread'][k])

# 3. too few cars -> shipped default; unknown quality -> nothing
assert A.fleet_baseline(recs({'a': ZOOM['Taycan']}), 'ZOOM')['source'] == 'shipped'
assert A.fleet_baseline(recs(ZOOM, 'STANDARD'), 'ZOOM')['source'] == 'shipped'
assert A.fleet_baseline([], 'STANDARD') is None

# 4. outliers: ID.4 stands out at the rear, the Taycan and the Ioniq 6 stand out nowhere
for car, expect in (('ID4', {'REAR'}), ('Taycan', set()), ('Ioniq6', set())):
    base = A.fleet_baseline(recs(ZOOM), 'ZOOM', exclude_case=car)
    got = set(A.outliers({k: dict(share=v) for k, v in ZOOM[car].items()}, base))
    assert got == expect, (car, got)

# 5. suggestions: an outlier is sized in counts, a car without outliers gets its hot spots
geom = dict(xmin=180.5, xmax=539.5, ymin=1.5, ymax=105.5, zc=136.5, hw=67.0, L=359.0, axles=[251.5, 468.5])
spots = [dict(pos=[193.5, 31.5, 157.5], share=6.3, zone='FRONT'), dict(pos=[535.5, 31.5, 139.5], share=5.0, zone='REAR')]
base = A.fleet_baseline(recs(ZOOM), 'ZOOM', exclude_case='ID4')
an = dict(zones={k: dict(share=v) for k, v in ZOOM['ID4'].items()}, spots=spots, geom=geom, dx=0.0144)
s = A.suggestions(an, True, base=base, cd=0.25)
assert [x['kind'] for x in s] == ['outlier'] and s[0]['zone'] == 'REAR' and 8 < s[0]['counts'] < 40, s
an['zones'] = {k: dict(share=v) for k, v in ZOOM['Taycan'].items()}
s = A.suggestions(an, True, base=A.fleet_baseline(recs(ZOOM), 'ZOOM', exclude_case='Taycan'), cd=0.209)
assert [x['kind'] for x in s] == ['hotspot', 'hotspot'] and [x['zone'] for x in s] == ['FRONT', 'REAR'], s
assert 'behind the nose' in s[0]['where'] and 'before the tail' in s[1]['where'], s
assert A.suggestions(an, True, base=None) == []
assert A.suggestions(an, False, base=None)[0]['zone'] == 'COOLING'

# 6. a wrong Real Length (dx 4x too small) no longer collapses the areas into one
import numpy as np
rng = np.random.default_rng(1)
n = 40000
pos = np.column_stack([rng.uniform(180, 540, n), rng.uniform(1.5, 105, n), rng.uniform(64, 209, n)])
ok = A._zone_masks(pos, 0.0144)[0]; bad = A._zone_masks(pos, 0.00355)[0]
assert bad['WHEELS'].mean() < 0.5 and bad['FRONT'].any() and bad['REAR'].any(), {k: v.mean() for k, v in bad.items()}
print("fleet tests ok", {k: round(float(v.mean()), 2) for k, v in bad.items()})

# 7. no geometry (restored from an older run, file reopened): no place is given instead of a wrong one
assert A.spot_place(spots[0], {}, 0.0144) == ''
assert A.suggestions(dict(zones=an['zones'], spots=spots, dx=0.0144, geom={}), True,
                     base=A.fleet_baseline(recs(ZOOM), 'ZOOM', exclude_case='Taycan'), cd=0.209)[0]['where'] == ''
print("no-geometry ok")
