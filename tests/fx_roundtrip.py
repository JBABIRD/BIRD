import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))  # tests/
ROOT = os.path.dirname(HERE)  # repository root (contains slipstream_aero/)
OUT = os.environ.get('SLIPSTREAM_TEST_OUT', os.path.join('/tmp', 'slipstream_tests'))
# triangles of test cars in tunnel axes (metres), exported from Blender: not in the repository
CARS = os.environ.get('SLIPSTREAM_TEST_CARS', os.path.join(HERE, 'data', 'wheel_test_cars.npz'))
import sys, time, os, numpy as np
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from slipstream_aero import fx_backend as fb, voxel
from sphere_test import icosphere
s3 = icosphere(3)
body = s3 * np.array([1.8, 4.4, 1.0]); body[..., 2] += 0.55
cab = s3 * np.array([1.4, 2.2, 0.9]); cab[..., 2] += 1.0; cab[..., 1] += 0.6   # cabin toward +Y = rear (nose is -Y)
tris = np.concatenate([body, cab])
# rotation as in the add-on: nose -Y -> flow +Y_world; tunnel x=+Y, y=Z, z=cross(x,y)=+X
xt = np.array([0, 1., 0]); yt = np.array([0, 0, 1.]); zt = np.cross(xt, yt); R = np.stack([xt, yt, zt])
P = tris.reshape(-1, 3) @ R.T; mn, mx = P.min(0), P.max(0)
plan = fb.Plan(mx - mn, 1.0, 100, vram_mb=int(sys.argv[1]) if len(sys.argv)>1 else 60, quality='FINE', tunnel='STANDARD', ground='MOVING')
print(plan.summary(), 'ds', plan.ds, 'dx m', round(plan.dx, 3))
s, t = plan.placement(mn, mx)
G = (P * s + t).reshape(-1, 3, 3)
print('model in tunnel grid: min', G.reshape(-1,3).min(0).round(2), 'max', G.reshape(-1,3).max(0).round(2), 'dims', (plan.W, plan.H, plan.D))
# probes: vertices of body with outward normals
V = body.reshape(-1, 3); Vg = (V @ R.T) * s + t; Nrm = (V - [0, 0, 0.55]) @ R.T
mock = os.path.join(OUT, 'mockfx'); case = os.path.join(mock, 'case') + os.sep
os.makedirs(os.path.join(mock, 'bin'), exist_ok=True)
exe = os.path.join(mock, 'bin', 'FluidX3D')  # mock FluidX3D: mock_fx.py behind a shell wrapper
open(exe, 'w').write('#!/bin/sh\nexec python3 %s %s\n' % (os.path.join(HERE, 'mock_fx.py'), os.path.join(mock, 'bin', 'x')))
os.chmod(exe, 0o755)
geo = fb.prepare_geometry(G, plan, Vg, Nrm); print('geometry info', geo['info'])
fb.write_case(mock, case, plan, fb.tunnel_to_fx(G), geo)
r = fb.Runner(exe, case); r.start()
while not r.done: time.sleep(0.1)
print('runner error:', r.error, 'frontal', r.frontal, 'progress', r.progress)
fld, solid, ds, samples = fb.read_field(case)
print('field', fld.shape, 'solid', solid.shape, solid.sum())
# reference: our own voxelization in tunnel coordinates, down-sampled the same way
lo, msk, _ = voxel.robust_solid(G, (plan.W, plan.H, plan.D)); msk[:, 0, :] = False if lo[1]==0 else msk[:, 0, :]
ref = np.zeros((plan.D, plan.H, plan.W), bool); ref[lo[2]:lo[2]+msk.shape[2], lo[1]:lo[1]+msk.shape[1], lo[0]:lo[0]+msk.shape[0]] = msk.transpose(2,1,0); fr_ref = int(ref.any(axis=2).sum())
D2, H2, W2 = solid.shape
refd = ref[:D2*ds, :H2*ds, :W2*ds].reshape(D2, ds, H2, ds, W2, ds).mean(axis=(1, 3, 5)) > 0.5
agree = (refd == solid).mean(); print('solid agreement %.4f, mismatched cells %d of %d solid' % (agree, (refd != solid).sum(), refd.sum()))
print('frontal mock %d vs tunnel-voxelizer %d' % (r.frontal, fr_ref))
# velocity components: tunnel u_flow should be lbm_u, u_up should grow with height (y index)
print('u_flow mean', fld[..., 0].mean().round(4), 'u_across max', abs(fld[..., 2]).max(), 'u_up corr w/ height', np.corrcoef(fld[..., 1].mean(axis=(0, 2)), np.arange(H2))[0, 1].round(3))
print('rho increases along flow (x):', np.all(np.diff(fld[0, 0, :, 3]) > 0))
st = fb.coefficient_stats(fb.read_forces(case), plan, r.frontal); print('Cd from mock forces (expect 0.5):', round(st['cd'], 4), 'Cl', round(st['cl'], 4))
rho = fb.read_probes(case); xf = Vg[:, 0]
print('probes found', int((rho>0).sum()), 'of', len(rho), '| marker within 6.5 cells of vertex flow position:', bool(np.all(np.abs((rho[rho>0]-1)/1e-4 - xf[rho>0]) < 6.5)))
