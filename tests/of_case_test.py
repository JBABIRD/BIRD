import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))  # tests/
ROOT = os.path.dirname(HERE)  # repository root (contains slipstream_aero/)
OUT = os.environ.get('SLIPSTREAM_TEST_OUT', os.path.join('/tmp', 'slipstream_tests'))
# triangles of test cars in tunnel axes (metres), exported from Blender: not in the repository
CARS = os.environ.get('SLIPSTREAM_TEST_CARS', os.path.join(HERE, 'data', 'wheel_test_cars.npz'))
import sys, time, os, numpy as np
sys.path.insert(0, ROOT)
from slipstream_aero import of_backend as ob
D = np.load(CARS)
fx_area = {'Porsche': 2.407, 'Lexus': 2.339, 'Zeekr': 2.848, 'Volkswagen': 2.804}
for k in D.files:
    T = D[k].reshape(-1, 3, 3).astype(np.float64)
    t0 = time.time()
    c = ob.Case(T, 100, 'STANDARD', 'MOVING', spin=True, cores=8, name=k)
    t1 = time.time()
    out = os.path.join(OUT, 'of_cases', k)
    c.write(out)
    sz = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(out) for f in fs) / 1e6
    print('%-10s prep %.1fs write %.1fs | area %.3f m2 (FluidX3D voxel %.3f) | skin %s | wheels %s | %s | %.0f MB'
          % (k, t1 - t0, time.time() - t1, c.area, fx_area[k],
             (c.skin_info['kept'], c.skin_info['total']) if c.skin_info else 'all',
             [(w['name'], round(2 * w['r'], 3), w['n']) for w in c.wheels], c.summary(), sz))
    print('    L %.2f H %.2f W %.2f | domain %s cells %s | grid %s pts' % (c.L, c.Hc, c.Wc,
          np.round(c.box[1] - c.box[0], 1), c.ncells, int(np.prod(c.grid['n']))))
