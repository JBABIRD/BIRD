# Mock FluidX3D: reads the case exactly like slipstream_setup.cpp, writes outputs with the same binary layout.
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))  # tests/
ROOT = os.path.dirname(HERE)  # repository root (contains slipstream_aero/)
OUT = os.environ.get('SLIPSTREAM_TEST_OUT', os.path.join('/tmp', 'slipstream_tests'))
# triangles of test cars in tunnel axes (metres), exported from Blender: not in the repository
CARS = os.environ.get('SLIPSTREAM_TEST_CARS', os.path.join(HERE, 'data', 'wheel_test_cars.npz'))
import sys, os, struct, numpy as np
sys.path.insert(0, ROOT)
from slipstream_aero import voxel
bin_dir = os.path.dirname(os.path.abspath(sys.argv[1]))
C = dict(l.strip().split('=', 1) for l in open(os.path.join(bin_dir, 'slipstream_case.txt')) if '=' in l and not l.startswith('#'))
d = C['dir']; Nx, Ny, Nz = int(C['nx']), int(C['ny']), int(C['nz']); ds = int(C['ds']); T = int(C['steps'])
hdr = np.frombuffer(open(d + 'solid.bin', 'rb').read(24), dtype='<u4')
m = np.frombuffer(open(d + 'solid.bin', 'rb').read()[24:], dtype=np.uint8).reshape(hdr[5], hdr[4], hdr[3])
solid_fx = np.zeros((Nz, Ny, Nx), bool)
solid_fx[hdr[2]:hdr[2]+hdr[5], hdr[1]:hdr[1]+hdr[4], hdr[0]:hdr[0]+hdr[3]] = m > 0
if C['ground'] == '1': solid_fx_ground = True
frontal = int(solid_fx.any(axis=1).sum())
print("Info: SLIPSTREAM start frontal=%d N=%d" % (frontal, Nx * Ny * Nz), flush=True)
with open(d + 'forces.csv', 'w') as f:
    f.write('t,Fx,Fy,Fz\n')
    for t in range(int(C['report_every']), T + 1, int(C['report_every'])):
        Fy = 0.5 * float(C['lbm_u']) ** 2 * frontal * 0.5  # Cd = 0.5 by construction
        f.write('%d,%g,%g,%g\n' % (t, 0.0, Fy, 0.1 * Fy))
        print("Info: SLIPSTREAM t=%d T=%d Fx=0 Fy=%g Fz=0 s=1.0 samples=0" % (t, T, Fy), flush=True)
open(d + 'info.txt', 'w').write('frontal_cells=%d\n' % frontal)
bx, by, bz = Nx // ds, Ny // ds, Nz // ds
sol = solid_fx[:bz * ds, :by * ds, :bx * ds].reshape(bz, ds, by, ds, bx, ds).mean(axis=(1, 3, 5)) > 0.5
data = np.zeros((bz, by, bx, 4), np.float32)
z = (np.arange(bz) * ds + (ds - 1) / 2)[:, None, None]
data[..., 1] = float(C['lbm_u']); data[..., 2] = 0.001 * z  # flow +y, a little up-flow growing with height
data[..., 3] = 1.0 + 0.0001 * (np.arange(by)[None, :, None])  # rho rises along the flow (marker)
with open(d + 'field.bin', 'wb') as f:
    f.write(struct.pack('<6I', 0x58464C53, bx, by, bz, ds, 10)); f.write(data.tobytes()); f.write(sol.astype(np.uint8).tobytes())
cells = np.frombuffer(open(d + 'probe_cells.bin', 'rb').read()[4:], dtype='<u8')
ok = cells < Nx * Ny * Nz
yfx = np.where(ok, (cells // Nx) % Ny, 0)
rho = np.where(ok, 1.0 + 0.0001 * yfx, -1.0).astype('<f4')
flat = solid_fx.reshape(-1)
assert not flat[cells[ok]].any(), "a probe cell is inside the solid"
with open(d + 'probes_out.bin', 'wb') as f:
    f.write(struct.pack('<I', len(rho))); f.write(rho.tobytes())
print("Info: SLIPSTREAM done samples=10", flush=True)
