import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))  # tests/
ROOT = os.path.dirname(HERE)  # repository root (contains slipstream_aero/)
OUT = os.environ.get('SLIPSTREAM_TEST_OUT', os.path.join('/tmp', 'slipstream_tests'))
# triangles of test cars in tunnel axes (metres), exported from Blender: not in the repository
CARS = os.environ.get('SLIPSTREAM_TEST_CARS', os.path.join(HERE, 'data', 'wheel_test_cars.npz'))
import sys, time, os, shutil, numpy as np
sys.path.insert(0, ROOT)
from slipstream_aero import of_backend as ob
class LocalRunner(ob.Runner):
    def _bash(self, script):
        return ['bash', '-c', script]
D = np.load(CARS)
T = D['Volkswagen'].reshape(-1, 3, 3).astype(np.float64)
case = ob.Case(T, 100, 'DRAFT', 'MOVING', spin=True, cores=4, name='ID4_test')
cdir = os.path.join(OUT, 'run_ID4')
shutil.rmtree(cdir, ignore_errors=True)
case.write(cdir)
env = dict(distro='local', bashrc=os.path.join(HERE, 'fakefoam', 'bashrc'))
for stop_at in (None, 300):
    r = LocalRunner(env, cdir, case.name, case.q['iters'], log=lambda s: print('   log:', s))
    r.start()
    stages = []
    while not r.done:
        time.sleep(0.05)
        if r.stage not in stages: stages.append(r.stage)
        if stop_at and r.it >= stop_at and not r.stopped:
            r.stop(); print('   -> stop requested at', r.it)
    print('stop_at', stop_at, '| stages', stages, '| it', r.it, '| progress %.2f' % r.progress, '| error', r.error, '| mesh', r.mesh_cells)
    co = ob.read_coefficients(cdir)
    res = ob.coefficient_stats(co, case.area)
    print('   rows', len(co.get('Time', [])), '| Cd %.4f (expect %.3f) Cl %.4f se %s drift %.4f' % (res['cd'], 0.744 / case.area, res['cl'], np.round(res['se'], 5), res['drift']))
    X, p = ob.read_surface_pressure(cdir)
    print('   surface', None if X is None else X.shape, '| Cp range %.2f..%.2f' % ((p.min() / (0.5 * case.V ** 2)), (p.max() / (0.5 * case.V ** 2))))
    fld, solid = ob.read_grid(cdir, dict(case.grid, V=case.V))
    print('   grid', fld.shape, 'solid %.1f%%' % (100 * solid.mean()), '| u_flow in air mean %.4f (u0 0.1)' % fld[~solid][:, 0].mean(),
          '| rho range %.4f..%.4f' % (fld[~solid][:, 3].min(), fld[~solid][:, 3].max()))
