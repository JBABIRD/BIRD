import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))  # tests/
ROOT = os.path.dirname(HERE)  # repository root (contains slipstream_aero/)
OUT = os.environ.get('SLIPSTREAM_TEST_OUT', os.path.join('/tmp', 'slipstream_tests'))
# triangles of test cars in tunnel axes (metres), exported from Blender: not in the repository
CARS = os.environ.get('SLIPSTREAM_TEST_CARS', os.path.join(HERE, 'data', 'wheel_test_cars.npz'))
import sys, time
import numpy as np
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from slipstream_aero import lbm, voxel, fields
from sphere_test import icosphere  # noqa (runs nothing heavy when imported? guard below)
res = sys.argv[1]; speed = float(sys.argv[2])
W, H, D = lbm.RESOLUTIONS[res]
# crude car: ellipsoid cabin + flattened ellipsoid body (two closed parts), world Z up, front toward -Y
s = icosphere(3)
body = s * np.array([1.8, 4.4, 1.0]); body[..., 2] += 0.55
cab = s * np.array([1.4, 2.2, 0.9]); cab[..., 2] += 1.0; cab[..., 1] += 0.4
rot = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float)  # world->tunnel: x_t=+Y, y_t=Z, z_t=X
t0 = time.time()
parts = []
G, M, sc = voxel.place_triangles(np.concatenate([body, cab]), rot, W, H, D, size=0.35, height=0.02)
n1 = len(body); parts = [G[:n1], G[n1:]]
solid, links, frontal, box = voxel.voxelize(parts, W, H, D, keep_thin=True)
print(f'voxelize {time.time()-t0:.2f}s frontal={frontal} box={box}')
Re = lbm.scaled_reynolds(speed)
tun = lbm.Tunnel(W, H, D, solid, links, frontal, 0.35 * W, Re, ground=True)
jd = lbm.Judge(W)
print(f'tau={tun.tau:.5f} simRe={tun.sim_re:.0f}')
t0 = time.time()
while True:
    F = np.zeros(3)
    for _ in range(50): F += tun.step()
    jd.add(50, tun.coefficients(F / 50)); st, done = jd.judge()
    if tun.steps % 200 == 0 and not tun.healthy():
        tun.damp = min(8, tun.damp * 1.6); tun.set_viscosity(); tun.reset(); jd = lbm.Judge(W); print('UNSTABLE -> damp', tun.damp)
    if done or tun.steps > 7 * jd.FT: break
r = jd.result
print(f'{st} steps={tun.steps} {time.time()-t0:.0f}s Cd={r["cd"]:.3f}±{r["se"][0]:.3f} Cl={r["cl"]:.3f}')
