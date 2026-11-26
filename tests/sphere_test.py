import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))  # tests/
ROOT = os.path.dirname(HERE)  # repository root (contains slipstream_aero/)
OUT = os.environ.get('SLIPSTREAM_TEST_OUT', os.path.join('/tmp', 'slipstream_tests'))
# triangles of test cars in tunnel axes (metres), exported from Blender: not in the repository
CARS = os.environ.get('SLIPSTREAM_TEST_CARS', os.path.join(HERE, 'data', 'wheel_test_cars.npz'))
"""Headless check: sphere benchmark (Slipstream validates ~0.77 Cd at Re 200 minus blockage effects)."""
import sys, time
import numpy as np
sys.path.insert(0, ROOT)
from slipstream_aero import lbm, voxel, fields


def icosphere(sub=3):
    t = (1 + 5 ** 0.5) / 2
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    V = [np.array(v, float) / np.linalg.norm(v) for v in V]
    for _ in range(sub):
        cache = {}
        def mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in cache:
                m = V[a] + V[b]; V.append(m / np.linalg.norm(m)); cache[k] = len(V) - 1
            return cache[k]
        NF = []
        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            NF += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = NF
    V = np.array(V) * 0.5
    return V[np.array(F)]


if __name__ == '__main__':
    res = sys.argv[1] if len(sys.argv) > 1 else 'LOW'
    Re = float(sys.argv[2]) if len(sys.argv) > 2 else 200
    W, H, D = lbm.RESOLUTIONS[res]
    tris = icosphere(4)
    t0 = time.time()
    G, M, s = voxel.place_triangles(tris, np.eye(3), W, H, D, size=0.12, height=0.5 - 0.06 * W / H, x_center=0.3)
    solid, links, frontal, box = voxel.voxelize([G], W, H, D, keep_thin=False)
    nf = (links['q'] >= 0).sum()
    print(f'voxelize {time.time()-t0:.2f}s  solid={solid.sum()} frontal={frontal} (ideal {np.pi*(0.06*W)**2:.0f}) links={links["c"].size} q found={nf}')
    diam = 0.12 * W
    tun = lbm.Tunnel(W, H, D, solid, links, frontal, diam, Re, ground=False)
    judge = lbm.Judge(W, precise=False)
    print(f'tau={tun.tau:.4f} sim Re={tun.sim_re:.0f} blockage={frontal/(H*D)*100:.1f}%')
    t0 = time.time()
    chunk = 50
    while True:
        F = np.zeros(3)
        for _ in range(chunk):
            F += tun.step(measure=True)
        judge.add(chunk, tun.coefficients(F / chunk))
        st, done = judge.judge()
        if tun.steps % 400 == 0:
            r = judge.result
            print(f'{tun.steps:6d} {time.time()-t0:6.1f}s {st:14s} cd={r["cd"] if r else float("nan"):.3f} healthy={tun.healthy()}', flush=True)
        if done or tun.steps > 8 * judge.FT:
            break
    r = judge.result
    dt = time.time() - t0
    print(f'DONE {st} steps={tun.steps} time={dt:.1f}s ({tun.steps/dt:.1f} steps/s, {tun.N*tun.steps/dt/1e6:.2f} Mcells/s)')
    print(f'Cd={r["cd"]:.3f} ± {r["se"][0]:.3f}  Cl={r["cl"]:.3f}  Cs={r["cs"]:.3f}')
    # fields smoke test
    tun.step(keep_fields=True); tun.add_to_average()
    fld = tun.field()
    lines = fields.trace_streamlines(fld, solid, fields.rake(box, W, H, D, 4, 4))
    print('streamlines', len(lines), [len(l[0]) for l in lines][:6])
    v, S = fields.slice_values(fld, solid, 'SIDE', D // 2, 'SWIRL', lbm.U0)
    print('slice', v.shape, float(np.nanmin(v)), float(np.nanmax(v)))
