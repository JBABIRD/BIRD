# Slipstream Aero - OpenFOAM engine (OpenFOAM v2606 from openfoam.com, run inside WSL2 Ubuntu).
#
# The add-on writes a complete steady RANS case (snappyHexMesh + simpleFoam, k-omega SST with wall functions) for
# the selected model, copies it into the WSL home folder, runs it there and reads back:
#   * force coefficients (forceCoeffs, Aref = 1 so the file holds Cd*A; divided by our own frontal area),
#   * time-averaged pressure on the car surface (surfaces sampling, raw format),
#   * time-averaged velocity and pressure on a regular grid around the car (cloud sampling), converted to the same
#     field layout the FluidX3D engine produces, so streamlines and slice planes are built by the same code.
# OpenFOAM is GPL software installed by the user; nothing of it is bundled here.
import os
import re
import subprocess
import threading
import time

import numpy as np

from . import voxel
from . import wheels as wheel_mod

NU_AIR = 1.5e-5        # m^2/s
OF_VERSION = "2606"    # target release; newer openfoamXXXX installs are used too
SINK = 0.01            # m: the ground plane cuts this much off the tyres (contact patch), standard practice
CREATE_NO_WINDOW = 0x08000000 if os.name == "nt" else 0

# base cell size s0 (m) of the blockMesh grid; levels are halvings of it:
#   surface (5 6) -> s0/32 .. s0/64, near box 4, wake box 3, underbody 5
QUALITY = {
    'DRAFT':    dict(s0=0.64, iters=800,  layers=2, label="Draft",    note="about 3 M cells, 10-20 mm on the surface"),
    'STANDARD': dict(s0=0.48, iters=1500, layers=3, label="Standard", note="about 8 M cells, 7.5-15 mm on the surface"),
    'FINE':     dict(s0=0.32, iters=2500, layers=3, label="Fine",     note="about 25 M cells, 5-10 mm on the surface"),
}
LEVELS = dict(surface=(5, 6), near=4, wake=3, under=5)


# ====================================================================================================== geometry
def frontal_area(T, px=0.005):
    """Projected area (m^2) of triangles T (n, 3, 3), tunnel axes in metres (x flow, y up, z across), seen along x."""
    Q = T[:, :, [2, 1]]  # (across, up)
    lo = Q.reshape(-1, 2).min(0) - 2 * px
    G = (Q - lo) / px
    nx, ny = (np.ceil(G.reshape(-1, 2).max(0)).astype(int) + 3)
    img = np.zeros((nx, ny), dtype=bool)
    gmin, gmax = np.floor(G.min(1)).astype(int), np.ceil(G.max(1)).astype(int)
    span = (gmax - gmin).max(1)
    # tiny triangles: mark their vertices and centroid
    small = span <= 1
    pts = np.concatenate([G[small].reshape(-1, 2), G[small].mean(1)])
    ij = np.floor(pts).astype(int)
    img[ij[:, 0], ij[:, 1]] = True
    # others: test pixel centres in the bounding box against the triangle (edge functions), in size groups
    rest = np.flatnonzero(~small)
    for lim in (2, 4, 8, 16, 32, 64, 128, 256, 100000):
        sel = rest[span[rest] <= lim]
        rest = rest[span[rest] > lim]
        if len(sel) == 0:
            continue
        if lim > 256:  # very large triangles one by one
            for t in sel:
                _raster_one(G[t], gmin[t], gmax[t], img)
            continue
        off = np.stack(np.meshgrid(np.arange(lim + 1), np.arange(lim + 1), indexing='ij'), -1).reshape(-1, 2)
        for c in range(0, len(sel), max(1, 400000 // len(off))):
            s = sel[c:c + max(1, 400000 // len(off))]
            P = gmin[s][:, None, :] + off[None] + 0.5  # pixel centres
            A, B, C = G[s, 0][:, None], G[s, 1][:, None], G[s, 2][:, None]
            inside = _in_tri(P, A, B, C)
            ii = np.floor(P[inside]).astype(int)
            ok = (ii[:, 0] < nx) & (ii[:, 1] < ny)
            img[ii[ok, 0], ii[ok, 1]] = True
    # close pinholes between splatted tiny triangles
    img = _close2d(img)
    return float(img.sum()) * px * px


def _in_tri(P, A, B, C):
    def edge(a, b, p):
        return (b[..., 0] - a[..., 0]) * (p[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (p[..., 0] - a[..., 0])
    e0, e1, e2 = edge(A, B, P), edge(B, C, P), edge(C, A, P)
    return ((e0 >= 0) & (e1 >= 0) & (e2 >= 0)) | ((e0 <= 0) & (e1 <= 0) & (e2 <= 0))


def _raster_one(g, lo, hi, img):
    xs, ys = np.meshgrid(np.arange(lo[0], hi[0] + 1), np.arange(lo[1], hi[1] + 1), indexing='ij')
    P = np.stack([xs.ravel() + 0.5, ys.ravel() + 0.5], -1)
    inside = _in_tri(P, g[0][None], g[1][None], g[2][None])
    ii = np.floor(P[inside]).astype(int)
    ok = (ii[:, 0] >= 0) & (ii[:, 1] >= 0) & (ii[:, 0] < img.shape[0]) & (ii[:, 1] < img.shape[1])
    img[ii[ok, 0], ii[ok, 1]] = True


def _close2d(img):
    d = img.copy()
    d[1:] |= img[:-1]; d[:-1] |= img[1:]; d[:, 1:] |= img[:, :-1]; d[:, :-1] |= img[:, 1:]
    e = d.copy()
    e[1:] &= d[:-1]; e[:-1] &= d[1:]; e[:, 1:] &= d[:, :-1]; e[:, :-1] &= d[:, 1:]
    return e | img


def outer_skin(T, h=0.025):
    """Indices of the triangles that face the outside air: interior parts (seats, engine, hidden geometry) more than
    about 3 cells (h, m) from the outside are dropped, so snappyHexMesh doesn't refine around them. Gaps in the
    shell up to ~2 h are sealed for this test."""
    lo = T.reshape(-1, 3).min(0) - 4 * h
    G = (T - lo) / h
    dims = np.ceil(G.reshape(-1, 3).max(0)).astype(int) + 5
    _lo, solid, info = voxel.robust_solid(G, dims, margin=3, supersample=1, close=1)
    full = np.zeros(tuple(dims), dtype=bool)
    sl = tuple(slice(int(a), int(a) + int(n)) for a, n in zip(_lo, solid.shape))
    full[sl] = solid
    air = ~full
    near = voxel._dilate(air, 3)
    c = np.floor(G.mean(1)).astype(int)
    c = np.clip(c, 0, dims - 1)
    keep = near[c[:, 0], c[:, 1], c[:, 2]]
    return np.flatnonzero(keep), dict(info, kept=int(keep.sum()), total=len(T))


def hull_surface(T, h=0.01, close=1, smooth=12):
    """Watertight outer hull of a model (triangles T in metres): the model is voxelized at h, gaps up to ~2*close
    cells are sealed and everything the outside air cannot reach is solid (as for FluidX3D); the boundary of that
    solid is extracted as a closed triangle surface (surface nets) and Taubin-smoothed. snappyHexMesh can't leak into
    it, and interior parts disappear. Returns (triangles (m, 3, 3) metres, info)."""
    T = np.asarray(T, dtype=np.float64)
    lo = T.reshape(-1, 3).min(0) - 3 * h
    G = (T - lo) / h
    dims = np.ceil(G.reshape(-1, 3).max(0)).astype(int) + 4
    # adaptive sealing: close bigger gaps until more sealing stops adding volume (a leaky shell gains a lot when its
    # gaps close; a sealed one only fills a few concave corners)
    best = None
    for c in range(max(1, close), 5):
        o, solid, info = voxel.robust_solid(G, dims, margin=3, supersample=1, close=c)
        vol = info['solid_cells'] * h ** 3
        if best is not None and vol < 1.05 * best[3]:
            o, solid, info = best[:3]
            break
        best = (o, solid, info, vol)
    info = dict(info, sealed_gap_m=2 * info['close'] * h)
    S = np.zeros(tuple(np.array(solid.shape) + 2), dtype=bool)  # one cell of air all around
    S[1:-1, 1:-1, 1:-1] = solid
    D = tuple(np.array(S.shape) - 1)  # dual cells between voxel centres
    corners = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    cnt = np.zeros(D, dtype=np.uint8)
    for a, b, c in corners:
        cnt += S[a:a + D[0], b:b + D[1], c:c + D[2]]
    mixed = (cnt > 0) & (cnt < 8)
    del cnt
    idx = np.nonzero(mixed)
    lin = np.ravel_multi_index(idx, D)
    I = np.stack(idx, 1)
    # vertex = mean of the midpoints of the dual cell's edges that cross the surface
    edges = [((0, 0, 0), (1, 0, 0)), ((0, 1, 0), (1, 1, 0)), ((0, 0, 1), (1, 0, 1)), ((0, 1, 1), (1, 1, 1)),
             ((0, 0, 0), (0, 1, 0)), ((1, 0, 0), (1, 1, 0)), ((0, 0, 1), (0, 1, 1)), ((1, 0, 1), (1, 1, 1)),
             ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 0, 1)), ((0, 1, 0), (0, 1, 1)), ((1, 1, 0), (1, 1, 1))]
    acc = np.zeros((len(I), 3))
    num = np.zeros(len(I))
    for ea, eb in edges:
        va = S[I[:, 0] + ea[0], I[:, 1] + ea[1], I[:, 2] + ea[2]]
        vb = S[I[:, 0] + eb[0], I[:, 1] + eb[1], I[:, 2] + eb[2]]
        ch = va != vb
        acc[ch] += 0.5 * (np.array(ea) + np.array(eb))
        num[ch] += 1
    V = I + acc / np.maximum(num, 1)[:, None]  # in voxel-centre units of S
    # one quad per pair of neighbouring voxels with different state, around the shared voxel-centre edge
    quads = []
    for ax in range(3):
        sl_a = [slice(None)] * 3
        sl_b = [slice(None)] * 3
        sl_a[ax] = slice(0, -1)
        sl_b[ax] = slice(1, None)
        A, B = S[tuple(sl_a)], S[tuple(sl_b)]
        diff = np.nonzero(A != B)
        P = np.stack(diff, 1)  # voxel p, neighbour p + e_ax
        out = A[diff]  # True: solid -> air along +ax (normal +ax)
        u, v = [(1, 2), (2, 0), (0, 1)][ax]  # in-plane axes, u x v = +ax
        cyc = []
        for du, dv in ((1, 1), (0, 1), (0, 0), (1, 0)):  # (-u,-v) -> (+u,-v) -> (+u,+v) -> (-u,+v)
            q = P.copy()
            q[:, u] -= du
            q[:, v] -= dv
            cyc.append(np.searchsorted(lin, np.ravel_multi_index(tuple(q.T), D)))
        cyc = np.stack(cyc, 1)
        cyc[~out] = cyc[~out][:, ::-1]
        quads.append(cyc)
    Q = np.concatenate(quads)
    F = np.concatenate([Q[:, [0, 1, 2]], Q[:, [0, 2, 3]]])
    # Taubin smoothing (no shrinking): uniform Laplacian over the triangle edges
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    deg = np.bincount(E[:, 0], minlength=len(V)).astype(float)
    for it in range(smooth):
        for lam in (0.5, -0.53):
            nb = np.zeros_like(V)
            np.add.at(nb, E[:, 0], V[E[:, 1]])
            V = V + lam * (nb / np.maximum(deg, 1)[:, None] - V)
    Xm = lo + h * (V - 1 + o + 0.5)  # S index i <-> grid cell (i - 1 + o), centre at +0.5
    tris = Xm[F]
    info = dict(info, hull_triangles=len(F), voxel=h)
    return tris, info


def split_wheels(T, wheels, margin=0.015):
    """Triangle index sets per wheel (tyre + rim inside the detected cylinder) and the rest (body). T in metres."""
    C = T.mean(1)
    taken = np.zeros(len(T), dtype=bool)
    out = []
    for w in wheels:
        cx, cy, _ = w['c']
        d = np.hypot(C[:, 0] - cx, C[:, 1] - cy)
        sel = (d <= w['r'] + margin) & (C[:, 2] >= w['z0'] - margin) & (C[:, 2] <= w['z1'] + margin) & ~taken
        taken |= sel
        out.append(np.flatnonzero(sel))
    return out, np.flatnonzero(~taken)


def write_stl(path, name, tris):
    """Binary STL (compact; snappyHexMesh names the patch after the geometry entry, not the solid name)."""
    t = np.asarray(tris, dtype=np.float64)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]
    rec = np.zeros(len(t), dtype=[('n', '<f4', 3), ('v', '<f4', 9), ('a', '<u2')])
    rec['n'] = n
    rec['v'] = t.reshape(-1, 9)
    with open(path, 'wb') as f:
        f.write(("Slipstream Aero %s" % name).encode('ascii', 'replace')[:80].ljust(80, b' '))
        f.write(np.uint32(len(t)).tobytes())
        f.write(rec.tobytes())


def write_stl_ascii(path, name, tris):
    """ASCII STL (kept for debugging)."""
    t = np.asarray(tris, dtype=np.float64)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]
    with open(path, 'w', encoding='ascii', newline='\n') as f:
        f.write("solid %s\n" % name)
        rows = np.concatenate([n, t.reshape(-1, 9)], axis=1)
        for r in rows:
            f.write(" facet normal %.6e %.6e %.6e\n  outer loop\n   vertex %.7e %.7e %.7e\n   vertex %.7e %.7e %.7e\n"
                    "   vertex %.7e %.7e %.7e\n  endloop\n endfacet\n" % tuple(r))
        f.write("endsolid %s\n" % name)


# ====================================================================================================== case
class Case:
    """Everything about one OpenFOAM run, in OpenFOAM coordinates: x = flow (car nose at x = 0), y = left of the
    tunnel (= -across), z = up (ground at z = 0). Tunnel axes in metres map as X = (t0 - fx, -(t2 - cz), t1 - g)."""

    def __init__(self, T, speed_kmh, quality='STANDARD', ground='MOVING', spin=True, cores=4, gap=0.0, skin=True,
                 name='case'):
        self.name = re.sub(r'[^A-Za-z0-9_.-]+', '_', name)[:60] or 'case'
        self.q = dict(QUALITY[quality], key=quality)
        self.ground = ground
        self.V = speed_kmh / 3.6
        self.cores = max(1, int(cores))
        T = np.asarray(T, dtype=np.float64)
        P = T.reshape(-1, 3)
        mn, mx = P.min(0), P.max(0)
        self.L, self.Hc, self.Wc = (mx - mn)  # length, height, width
        floor = ground in ('MOVING', 'FIXED')
        self.sink = SINK if (floor and gap <= 0) else 0.0
        g = mn[1] + self.sink - (gap if floor else 0.0)
        self.offset = np.array([mn[0], g, 0.5 * (mn[2] + mx[2])])  # tunnel metres of the OpenFOAM origin
        self.notes = []
        # watertight outer hull: game models are rarely closed shells, and snappyHexMesh would mesh (and let air
        # through) the inside of the car (tested: ID.4 interior fully meshed, drag about 2x). The hull is sealed like
        # the FluidX3D voxel model and has no interior parts.
        self.skin_info = None
        Ts = T
        if skin:
            Ts, hinfo = hull_surface(T, h=0.01)
            self.skin_info = hinfo
            self.notes.append("Watertight hull: %d triangles, gaps up to %.0f cm sealed, %.2f m\u00b3."
                              % (len(Ts), 100 * hinfo['sealed_gap_m'], hinfo['solid_cells'] * 0.01 ** 3))
        X = self.to_of(Ts)
        self.area = frontal_area(Ts)
        # wheels: detected on the original triangles (exact), patches cut from the simulated surface
        self.wheels = []
        wparts, body = [], np.arange(len(X))
        if floor:
            W, _ = wheel_mod.detect_wheels(T, 1.0)
            if W:
                wparts, body = split_wheels(Ts, W)
                for w, idx in zip(W, wparts):
                    c = self.to_of(np.array(w['c']))
                    front = c[0] < 0.5 * self.L
                    left = c[1] < 0.0  # car drives towards -x: its left side is -y
                    w = dict(w, of_c=c, name="wheel_%s%s" % ('f' if front else 'r', 'l' if left else 'r'), n=len(idx))
                    self.wheels.append(w)
                names = [w['name'] for w in self.wheels]
                for i, w in enumerate(self.wheels):  # unique names if detection found more than 4
                    if names.count(w['name']) > 1:
                        w['name'] += str(i)
        self.spin = bool(spin and ground == 'MOVING' and self.wheels)
        self.parts = [('body', X[body])] + [(w['name'], X[idx]) for w, idx in zip(self.wheels, wparts) if len(idx)]
        self.wheels = [w for w, idx in zip(self.wheels, wparts) if len(idx)]
        self._domain()

    # ---------------------------------------------------------------- coordinates
    def to_of(self, T):
        T = np.asarray(T, dtype=np.float64)
        X = np.empty_like(T)
        X[..., 0] = T[..., 0] - self.offset[0]
        X[..., 1] = -(T[..., 2] - self.offset[2])
        X[..., 2] = T[..., 1] - self.offset[1]
        return X

    def to_tunnel(self, X):
        X = np.asarray(X, dtype=np.float64)
        T = np.empty_like(X)
        T[..., 0] = X[..., 0] + self.offset[0]
        T[..., 1] = X[..., 2] + self.offset[1]
        T[..., 2] = -X[..., 1] + self.offset[2]
        return T

    # ---------------------------------------------------------------- domain, refinement boxes, sample grid
    def _domain(self):
        L, H, W = self.L, self.Hc, self.Wc
        s0 = self.q['s0']
        floor = self.ground in ('MOVING', 'FIXED')
        x0, x1 = -3.0 * L, 7.0 * L
        y1 = 0.5 * W + 4.0 * W
        z0 = 0.0 if floor else -5.0 * H
        z1 = (6.0 * H) if floor else 5.0 * H
        z1 += self.sink
        n = [max(4, int(round((x1 - x0) / s0))), max(4, int(round(2 * y1 / s0))), max(4, int(round((z1 - z0) / s0)))]
        # stretch the box so cells are exactly s0-ish cubes
        self.box = (np.array([x0, -y1, z0]), np.array([x0 + n[0] * s0, -y1 + n[1] * s0, z0 + n[2] * s0]))
        self.ncells = n
        top = self.Hc + self.sink
        self.near = (np.array([-0.15 * L, -0.5 * W - 0.15 * W, z0]), np.array([1.6 * L, 0.5 * W + 0.15 * W, top + 0.25 * H]))
        self.wake = (np.array([-0.3 * L, -0.5 * W - 0.3 * W, z0]), np.array([3.0 * L, 0.5 * W + 0.3 * W, top + 0.6 * H]))
        self.under = (np.array([-0.05 * L, -0.5 * W - 0.05 * W, z0]), np.array([1.15 * L, 0.5 * W + 0.05 * W, 0.4 * H]))
        # a point in the air, not on a cell face: in front of the car, high up
        self.inside = np.array([-1.5 * L + 0.0137, 0.0119, z0 + 0.5 * (z1 - z0) + 0.0131])
        # sample grid for the visuals: flow region around the car, about L/60 spacing
        h = L / 50.0
        g0 = np.array([-0.6 * L, -0.5 * W - 0.6 * W, (0.0 if floor else -0.8 * H)])
        g1 = np.array([2.4 * L, 0.5 * W + 0.6 * W, top + 1.0 * H])
        cnt = np.maximum(np.round((g1 - g0) / h).astype(int), 4)
        self.grid = dict(h=h, origin=g0, n=cnt)  # OpenFOAM axes
        self.est_cells = self.estimate_cells()

    def estimate_cells(self):
        """Rough cell count (for the planner): volume of each refinement box at its level + surface cells."""
        s0 = self.q['s0']
        vol = lambda b: float(np.prod(np.maximum(b[1] - b[0], 0)))
        cell = lambda lvl: (s0 / 2 ** lvl) ** 3
        n = np.prod(self.ncells)
        n += vol(self.wake) / cell(LEVELS['wake'])
        n += vol(self.near) / cell(LEVELS['near'])
        n += vol(self.under) / cell(LEVELS['under']) * 0.5
        surf = 2.2 * (self.L * self.Hc + self.L * self.Wc + self.Hc * self.Wc)  # rough car surface (m^2)
        hs = s0 / 2 ** LEVELS['surface'][1]
        n += surf / hs ** 2 * (3 + self.q['layers'])
        return int(n)

    # ---------------------------------------------------------------- writing
    def write(self, case_dir):
        os.makedirs(case_dir, exist_ok=True)
        for d in ('0.orig', 'constant/triSurface', 'system'):
            os.makedirs(os.path.join(case_dir, d), exist_ok=True)
        for name, tris in self.parts:
            write_stl(os.path.join(case_dir, 'constant', 'triSurface', name + '.stl'), name, tris)
        files = {
            'system/controlDict': self._control(),
            'system/fvSchemes': FV_SCHEMES,
            'system/fvSolution': FV_SOLUTION,
            'system/blockMeshDict': self._blockmesh(),
            'system/snappyHexMeshDict': self._snappy(),
            'system/decomposeParDict': DECOMPOSE % self.cores,
            'system/gridSampleDict': self._grid_points(),
            'constant/transportProperties': TRANSPORT % NU_AIR,
            'constant/fvOptions': FV_OPTIONS % (3.0 * self.V),
            'constant/momentumTransport': TURBULENCE,
            'constant/turbulenceProperties': TURBULENCE,
            '0.orig/U': self._field_U(),
            '0.orig/p': self._field_p(),
            '0.orig/k': self._field_k(),
            '0.orig/omega': self._field_omega(),
            '0.orig/nut': self._field_nut(),
            'Allrun': ALLRUN % dict(n=self.cores),
        }
        for rel, text in files.items():
            with open(os.path.join(case_dir, *rel.split('/')), 'w', encoding='ascii', newline='\n') as f:
                f.write(text)
        with open(os.path.join(case_dir, 'slipstream.txt'), 'w', encoding='ascii', newline='\n') as f:
            f.write("speed=%.6f\narea=%.6f\niters=%d\nquality=%s\nwheels=%d\nspin=%d\nest_cells=%d\n"
                    % (self.V, self.area, self.q['iters'], self.q['key'], len(self.wheels), int(self.spin),
                       self.est_cells))

    def _hdr(self, cls, obj, loc=None):
        return HEADER % dict(cls=cls, obj=obj, loc=('    location    "%s";\n' % loc) if loc else '')

    def _control(self):
        it = self.q['iters']
        avg = int(0.7 * it)
        patches = ' '.join(['body'] + [w['name'] for w in self.wheels])
        return (self._hdr('dictionary', 'controlDict', 'system') + CONTROL % dict(
            iters=it, avg=avg, patches=patches, V=self.V, cofr="%.4f 0 %.4f" % (0.5 * self.L, 0.3 * self.Hc)))

    def _blockmesh(self):
        (x0, y0, z0), (x1, y1, z1) = self.box
        nx, ny, nz = self.ncells
        return self._hdr('dictionary', 'blockMeshDict', 'system') + BLOCKMESH % dict(
            x0=x0, y0=y0, z0=z0, x1=x1, y1=y1, z1=z1, nx=nx, ny=ny, nz=nz,
            bottom='wall' if self.ground in ('MOVING', 'FIXED') else 'patch')

    def _snappy(self):
        lv = LEVELS
        geo, surf, layers = [], [], []
        for name, _ in self.parts:
            geo.append("    %s.stl\n    {\n        type triSurfaceMesh;\n        name %s;\n    }" % (name, name))
            surf.append("        %s\n        {\n            level (%d %d);\n            patchInfo { type wall; inGroups (car); }\n        }"
                        % (name, lv['surface'][0], lv['surface'][1]))
            layers.append("            %s { nSurfaceLayers %d; }" % (name, self.q['layers'] if name == 'body'
                                                                     else max(1, self.q['layers'] - 1)))
        for key, b in (('nearBox', self.near), ('wakeBox', self.wake), ('underBox', self.under)):
            geo.append("    %s\n    {\n        type searchableBox;\n        min (%.5f %.5f %.5f);\n        max (%.5f %.5f %.5f);\n    }"
                       % ((key,) + tuple(b[0]) + tuple(b[1])))
        regions = ("        wakeBox { mode inside; levels ((1e15 %d)); }\n        nearBox { mode inside; levels ((1e15 %d)); }\n"
                   "        underBox { mode inside; levels ((1e15 %d)); }" % (lv['wake'], lv['near'], lv['under']))
        return self._hdr('dictionary', 'snappyHexMeshDict', 'system') + SNAPPY % dict(
            geometry='\n'.join(geo), surfaces='\n'.join(surf), regions=regions, layers='\n'.join(layers),
            inside="%.5f %.5f %.5f" % tuple(self.inside))

    def grid_points(self):
        g = self.grid
        h, o, n = g['h'], g['origin'], g['n']
        ii, jj, kk = np.meshgrid(np.arange(n[0]), np.arange(n[1]), np.arange(n[2]), indexing='ij')
        return o + (np.stack([ii, jj, kk], -1).reshape(-1, 3) + 0.5) * h

    def _grid_points(self):
        """Function object sampling UMean/pMean on a regular grid around the car (for the Blender visuals); included
        by controlDict at the functions level (an #include inside the sets list is not read by OpenFOAM)."""
        P = self.grid_points()
        body = '\n'.join("                (%.5f %.5f %.5f)" % tuple(p) for p in P)
        return ("// sample grid for the Blender visuals (written by Slipstream Aero)\n"
                "gridSample\n{\n    type            sets;\n    libs            (sampling);\n    writeControl    writeTime;\n"
                "    setFormat       raw;\n    interpolationScheme cellPoint;\n    fields          (UMean pMean U p);\n"
                "    sets\n    (\n        grid\n        {\n            type        cloud;\n            axis        xyz;\n"
                "            points\n            (\n%s\n            );\n        }\n    );\n}\n" % body)

    # ---------------------------------------------------------------- fields
    def _wheel_U(self):
        out = []
        for w in self.wheels:
            c = w['of_c']
            if self.spin:
                # rolling: omega = V/r about -y, so the tyre bottom moves with the road (+x)
                out.append("    %s\n    {\n        type            rotatingWallVelocity;\n        origin          (%.5f %.5f %.5f);\n"
                           "        axis            (0 -1 0);\n        omega           %.6f;\n        value           uniform (0 0 0);\n    }"
                           % (w['name'], c[0], c[1], c[2], self.V / w['r']))
            else:
                out.append("    %s\n    {\n        type            noSlip;\n    }" % w['name'])
        return '\n'.join(out)

    def _ground(self, field):
        if self.ground == 'NONE':
            return "    ground { type slip; }" if field in ('U', 'p', 'k', 'omega') else "    ground { type calculated; value uniform 0; }"
        if field == 'U':
            if self.ground == 'MOVING':
                return "    ground\n    {\n        type            fixedValue;\n        value           uniform (%.6f 0 0);\n    }" % self.V
            return "    ground { type noSlip; }"
        return {'p': "    ground { type zeroGradient; }",
                'k': "    ground { type kqRWallFunction; value $internalField; }",
                'omega': "    ground { type omegaWallFunction; value $internalField; }",
                'nut': "    ground { type nutkWallFunction; value uniform 0; }"}[field]

    def _turb(self):
        k = 1.5 * (0.01 * self.V) ** 2
        omega = np.sqrt(k) / (0.09 ** 0.25 * 0.1 * max(self.Hc, 0.1))
        return k, omega

    def _field(self, cls, obj, dims, internal, inlet, outlet, walls, wheel_entries, ground):
        return (self._hdr(cls, obj, '0') + "dimensions      %s;\n\ninternalField   %s;\n\nboundaryField\n{\n"
                "    #includeEtc \"caseDicts/setConstraintTypes\"\n\n%s\n%s\n    \"(top|sides)\" { type slip; }\n%s\n    body\n%s\n%s\n}\n" % (
                    dims, internal, inlet, outlet, ground, walls, wheel_entries))

    def _field_U(self):
        v = "uniform (%.6f 0 0)" % self.V
        return self._field('volVectorField', 'U', '[0 1 -1 0 0 0 0]', v,
                           "    inlet\n    {\n        type            fixedValue;\n        value           %s;\n    }" % v,
                           "    outlet\n    {\n        type            inletOutlet;\n        inletValue      uniform (0 0 0);\n        value           %s;\n    }" % v,
                           "    {\n        type            noSlip;\n    }", self._wheel_U(), self._ground('U'))

    def _per_wheel(self, entry):
        return '\n'.join("    %s\n%s" % (w['name'], entry) for w in self.wheels)

    def _field_p(self):
        wall = "    {\n        type            zeroGradient;\n    }"
        return self._field('volScalarField', 'p', '[0 2 -2 0 0 0 0]', 'uniform 0',
                           "    inlet\n    {\n        type            zeroGradient;\n    }",
                           "    outlet\n    {\n        type            fixedValue;\n        value           uniform 0;\n    }",
                           wall, self._per_wheel(wall), self._ground('p'))

    def _field_k(self):
        k, _ = self._turb()
        wall = "    {\n        type            kqRWallFunction;\n        value           uniform %.6g;\n    }" % k
        return self._field('volScalarField', 'k', '[0 2 -2 0 0 0 0]', 'uniform %.6g' % k,
                           "    inlet\n    {\n        type            fixedValue;\n        value           uniform %.6g;\n    }" % k,
                           "    outlet\n    {\n        type            inletOutlet;\n        inletValue      uniform %.6g;\n        value           uniform %.6g;\n    }" % (k, k),
                           wall, self._per_wheel(wall), self._ground('k').replace('$internalField', 'uniform %.6g' % k))

    def _field_omega(self):
        _, w = self._turb()
        wall = "    {\n        type            omegaWallFunction;\n        value           uniform %.6g;\n    }" % w
        return self._field('volScalarField', 'omega', '[0 0 -1 0 0 0 0]', 'uniform %.6g' % w,
                           "    inlet\n    {\n        type            fixedValue;\n        value           uniform %.6g;\n    }" % w,
                           "    outlet\n    {\n        type            inletOutlet;\n        inletValue      uniform %.6g;\n        value           uniform %.6g;\n    }" % (w, w),
                           wall, self._per_wheel(wall), self._ground('omega').replace('$internalField', 'uniform %.6g' % w))

    def _field_nut(self):
        wall = "    {\n        type            nutUSpaldingWallFunction;\n        value           uniform 0;\n    }"
        return self._field('volScalarField', 'nut', '[0 2 -1 0 0 0 0]', 'uniform 0',
                           "    inlet\n    {\n        type            calculated;\n        value           uniform 0;\n    }",
                           "    outlet\n    {\n        type            calculated;\n        value           uniform 0;\n    }",
                           wall, self._per_wheel(wall), self._ground('nut'))

    def summary(self):
        n = self.est_cells
        return ("OpenFOAM %s: ~%.1f M cells (estimate), %d iterations on %d cores, %d wheel%s%s"
                % (self.q['label'], n / 1e6, self.q['iters'], self.cores, len(self.wheels),
                   '' if len(self.wheels) == 1 else 's', ' spinning' if self.spin else ''))


# ====================================================================================================== dictionaries
HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  Written by Slipstream Aero (Blender add-on) for OpenFOAM v2606 (openfoam.com)
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       %(cls)s;
%(loc)s    object      %(obj)s;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""

CONTROL = """application     simpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         %(iters)d;
deltaT          1;
writeControl    timeStep;
writeInterval   %(iters)d;
purgeWrite      0;
writeFormat     binary;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;

functions
{
    forceCoeffs1
    {
        type            forceCoeffs;
        libs            (forces);
        writeControl    timeStep;
        writeInterval   1;
        log             no;
        patches         (%(patches)s);
        rho             rhoInf;
        rhoInf          1;
        liftDir         (0 0 1);
        dragDir         (1 0 0);
        CofR            (%(cofr)s);
        pitchAxis       (0 1 0);
        magUInf         %(V).6f;
        lRef            1;
        Aref            1;
    }

    fieldAverage1
    {
        type            fieldAverage;
        libs            (fieldFunctionObjects);
        timeStart       %(avg)d;
        writeControl    writeTime;
        fields
        (
            U { mean on; prime2Mean off; base time; }
            p { mean on; prime2Mean off; base time; }
        );
    }

    surfacesCar
    {
        type            surfaces;
        libs            (sampling);
        writeControl    writeTime;
        surfaceFormat   raw;
        interpolationScheme cell;
        fields          (pMean p);
        surfaces
        (
            car
            {
                type        patch;
                patches     (body "wheel_.*");
                interpolate false;
            }
        );
    }

    #include "gridSampleDict"
}

// ************************************************************************* //
"""

BLOCKMESH = """scale   1;

vertices
(
    (%(x0).5f %(y0).5f %(z0).5f)
    (%(x1).5f %(y0).5f %(z0).5f)
    (%(x1).5f %(y1).5f %(z0).5f)
    (%(x0).5f %(y1).5f %(z0).5f)
    (%(x0).5f %(y0).5f %(z1).5f)
    (%(x1).5f %(y0).5f %(z1).5f)
    (%(x1).5f %(y1).5f %(z1).5f)
    (%(x0).5f %(y1).5f %(z1).5f)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (%(nx)d %(ny)d %(nz)d) simpleGrading (1 1 1)
);

edges
(
);

boundary
(
    inlet
    {
        type patch;
        faces ((0 4 7 3));
    }
    outlet
    {
        type patch;
        faces ((1 2 6 5));
    }
    ground
    {
        type %(bottom)s;
        faces ((0 3 2 1));
    }
    top
    {
        type patch;
        faces ((4 5 6 7));
    }
    sides
    {
        type patch;
        faces ((0 1 5 4) (3 7 6 2));
    }
);

// ************************************************************************* //
"""

SNAPPY = """castellatedMesh true;
snap            true;
addLayers       true;

geometry
{
%(geometry)s
}

castellatedMeshControls
{
    maxLocalCells       20000000;
    maxGlobalCells      150000000;
    minRefinementCells  10;
    maxLoadUnbalance    0.10;
    nCellsBetweenLevels 3;

    features
    (
    );

    refinementSurfaces
    {
%(surfaces)s
    }

    resolveFeatureAngle 30;

    refinementRegions
    {
%(regions)s
    }

    locationInMesh (%(inside)s);
    allowFreeStandingZoneFaces true;
}

snapControls
{
    nSmoothPatch        3;
    tolerance           2.0;
    nSolveIter          50;
    nRelaxIter          5;
    nFeatureSnapIter    10;
    implicitFeatureSnap true;
    explicitFeatureSnap false;
    multiRegionFeatureSnap false;
}

addLayersControls
{
    relativeSizes       true;
    layers
    {
%(layers)s
    }
    expansionRatio      1.2;
    finalLayerThickness 0.5;
    minThickness        0.1;
    nGrow               0;
    featureAngle        130;
    slipFeatureAngle    30;
    nRelaxIter          3;
    nSmoothSurfaceNormals 1;
    nSmoothNormals      3;
    nSmoothThickness    10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedialAxisAngle  90;
    nBufferCellsNoExtrude 0;
    nLayerIter          30;
    nRelaxedIter        15;
}

meshQualityControls
{
    maxNonOrtho         65;
    maxBoundarySkewness 20;
    maxInternalSkewness 4;
    maxConcave          80;
    minVol              1e-13;
    minTetQuality       1e-15;
    minArea             -1;
    minTwist            0.02;
    minDeterminant      0.001;
    minFaceWeight       0.05;
    minVolRatio         0.01;
    minTriangleTwist    -1;
    nSmoothScale        4;
    errorReduction      0.75;
    relaxed
    {
        maxNonOrtho     75;
    }
}

mergeTolerance 1e-6;

// ************************************************************************* //
"""

FV_SCHEMES = HEADER % dict(cls='dictionary', obj='fvSchemes', loc='    location    "system";\n') + """ddtSchemes
{
    default         steadyState;
}

gradSchemes
{
    default         Gauss linear;
    grad(U)         cellLimited Gauss linear 1;
    grad(k)         cellLimited Gauss linear 1;
    grad(omega)     cellLimited Gauss linear 1;
}

divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwindV grad(U);
    div(phi,k)      bounded Gauss upwind;
    div(phi,omega)  bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}

laplacianSchemes
{
    default         Gauss linear limited corrected 0.33;
}

interpolationSchemes
{
    default         linear;
}

snGradSchemes
{
    default         limited corrected 0.33;
}

wallDist
{
    method          meshWave;
}

// ************************************************************************* //
"""

FV_SOLUTION = HEADER % dict(cls='dictionary', obj='fvSolution', loc='    location    "system";\n') + """solvers
{
    p
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-7;
        relTol          0.05;
    }

    Phi
    {
        $p;
    }

    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        tolerance       1e-8;
        relTol          0.1;
        nSweeps         1;
    }
}

SIMPLE
{
    nNonOrthogonalCorrectors 0;
    consistent      no;
}

potentialFlow
{
    nNonOrthogonalCorrectors 10;
}

relaxationFactors
{
    fields
    {
        p               0.3;
    }
    equations
    {
        U               0.7;
        k               0.5;
        omega           0.5;
    }
}

// ************************************************************************* //
"""

DECOMPOSE = HEADER % dict(cls='dictionary', obj='decomposeParDict', loc='    location    "system";\n') + """numberOfSubdomains %d;

method          scotch;

// ************************************************************************* //
"""

# Safety net for steady RANS on snappyHexMesh meshes of game models: a few bad cells (contact patch, sharp
# corners) can blow up the whole solution; velocities above 3x the wind speed are damped there.
FV_OPTIONS = HEADER % dict(cls='dictionary', obj='fvOptions', loc='    location    "constant";\n') + """velocityDamper
{
    type            velocityDampingConstraint;
    active          yes;
    selectionMode   all;
    UMax            %.3f;
}

// ************************************************************************* //
"""

TRANSPORT = HEADER % dict(cls='dictionary', obj='transportProperties', loc='    location    "constant";\n') + """transportModel  Newtonian;

nu              %.6g;

// ************************************************************************* //
"""

TURBULENCE = HEADER % dict(cls='dictionary', obj='turbulenceProperties', loc='    location    "constant";\n') + """simulationType  RAS;

RAS
{
    RASModel        kOmegaSST;
    turbulence      on;
    printCoeffs     on;
}

// ************************************************************************* //
"""

# Every step echoes a SLIPSTREAM marker for the progress bar; logs are kept for troubleshooting.
ALLRUN = r"""#!/bin/bash
# Written by Slipstream Aero (Blender add-on). Runs the whole case; logs are in log.*
cd "${0%%/*}" || exit 1
NP=%(n)d
run() { # run <log> <command...>
    local log=$1; shift
    echo "SLIPSTREAM step=$log"
    "$@" > log.$log 2>&1
    local rc=$?
    if [ $rc -ne 0 ]; then echo "SLIPSTREAM failed=$log"; tail -n 30 log.$log; exit $rc; fi
}
runpar() { # runpar <log> <command...>  (parallel when NP > 1)
    local log=$1; shift
    if [ "$NP" -gt 1 ]; then run "$log" mpirun --oversubscribe -np $NP "$@" -parallel; else run "$log" "$@"; fi
}
HASH=$(cat constant/triSurface/*.stl system/blockMeshDict system/snappyHexMeshDict system/decomposeParDict | md5sum | cut -c1-32)
if [ -f mesh.hash ] && [ "$(cat mesh.hash)" = "$HASH" ] && { [ "$NP" -eq 1 ] && [ -d constant/polyMesh ] || [ -d processor0/constant/polyMesh ]; }; then
    echo "SLIPSTREAM note=mesh reused (same model and mesh settings)"
    rm -rf postProcessing log.potentialFoam log.simpleFoam
    for d in processor* .; do find "$d" -maxdepth 1 -regextype posix-extended -regex '.*/[0-9.e+-]+' -exec rm -rf {} + ; done
else
    rm -rf 0 processor* postProcessing log.* mesh.hash constant/polyMesh
    mkdir -p 0
    run blockMesh blockMesh
    if [ "$NP" -gt 1 ]; then run decomposePar decomposePar -force; fi
    echo "SLIPSTREAM stage=mesh"
    runpar snappyHexMesh snappyHexMesh -overwrite
    echo "$HASH" > mesh.hash
fi
if [ "$NP" -gt 1 ]; then
    for d in processor*; do rm -rf "$d/0"; cp -r 0.orig "$d/0"; done
else
    rm -rf 0; cp -r 0.orig 0
fi
if [ "$NP" -gt 1 ]; then mpirun --oversubscribe -np $NP checkMesh -constant -parallel > log.checkMesh 2>&1; else checkMesh -constant > log.checkMesh 2>&1; fi
grep -h "cells:" log.checkMesh | head -n 1 | sed 's/^/SLIPSTREAM mesh /'
echo "SLIPSTREAM stage=init"
if [ "$NP" -gt 1 ]; then
    mpirun --oversubscribe -np $NP potentialFoam -parallel -noFunctionObjects > log.potentialFoam 2>&1 || echo "SLIPSTREAM note=potentialFoam skipped"
else
    potentialFoam -noFunctionObjects > log.potentialFoam 2>&1 || echo "SLIPSTREAM note=potentialFoam skipped"
fi
echo "SLIPSTREAM stage=solve"
if [ "$NP" -gt 1 ]; then
    mpirun --oversubscribe -np $NP simpleFoam -parallel 2>&1 | tee log.simpleFoam | grep --line-buffered -E "^Time = |FOAM FATAL|FOAM aborting"
else
    simpleFoam 2>&1 | tee log.simpleFoam | grep --line-buffered -E "^Time = |FOAM FATAL|FOAM aborting"
fi
if grep -q "FOAM FATAL" log.simpleFoam || ! grep -q "^End" log.simpleFoam; then echo "SLIPSTREAM failed=simpleFoam"; tail -n 30 log.simpleFoam; exit 1; fi
echo "SLIPSTREAM stage=done"
"""


# ====================================================================================================== WSL
def _run(cmd, timeout=60):
    try:
        p = subprocess.run(cmd, capture_output=True, timeout=timeout, creationflags=CREATE_NO_WINDOW)
    except (OSError, subprocess.TimeoutExpired) as e:
        return -1, str(e)
    out = p.stdout + p.stderr
    for enc in ('utf-8', 'utf-16-le'):
        try:
            s = out.decode(enc)
            if '\x00' not in s:
                return p.returncode, s
        except UnicodeDecodeError:
            pass
    return p.returncode, out.decode('utf-8', 'replace').replace('\x00', '')


def find_openfoam():
    """Look for OpenFOAM (openfoam.com packages) in the WSL distributions.
    Returns dict(distro, bashrc, version, cores, mem_gb) or dict(error=..., help=...)."""
    code, out = _run(['wsl', '-l', '-q'], timeout=30)
    if code != 0:
        return dict(error="WSL is not installed (or not working).", help=INSTALL_HELP)
    distros = [d.strip() for d in out.replace('\r', '').split('\n') if d.strip() and 'docker' not in d.lower()]
    if not distros:
        return dict(error="WSL has no Linux distribution yet.", help=INSTALL_HELP)
    for d in distros:
        code, out = _run(['wsl', '-d', d, '--exec', 'bash', '-c',
                          'ls -d /usr/lib/openfoam/openfoam*/etc/bashrc 2>/dev/null; echo NPROC $(nproc); '
                          'echo MEM $(awk \'/MemTotal/ {print int($2/1048576)}\' /proc/meminfo)'], timeout=60)
        if code != 0:
            continue
        found = sorted(l.strip() for l in out.splitlines() if l.strip().endswith('/etc/bashrc'))
        cores = next((int(l.split()[1]) for l in out.splitlines() if l.startswith('NPROC ')), 1)
        mem = next((int(l.split()[1]) for l in out.splitlines() if l.startswith('MEM ')), 0)
        if found:
            bashrc = found[-1]
            ver = re.search(r'openfoam(\d+)', bashrc)
            return dict(distro=d, bashrc=bashrc, version=ver.group(1) if ver else '?', cores=cores, mem_gb=mem)
    return dict(error="OpenFOAM is not installed in WSL (%s)." % ', '.join(distros), help=INSTALL_HELP)


INSTALL_HELP = ("One-time setup: open PowerShell as administrator and run  wsl --install -d Ubuntu-24.04  "
                "(restart if asked, then create a Linux user). In the Ubuntu window run  "
                "curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash  and then  "
                "sudo apt-get install -y openfoam2606-default")


def wsl_path(win_path):
    p = os.path.abspath(win_path).replace('\\', '/')
    m = re.match(r'^([A-Za-z]):/(.*)$', p)
    return "/mnt/%s/%s" % (m.group(1).lower(), m.group(2)) if m else p


class Runner:
    """Copies the case into the WSL home folder (much faster than /mnt/c), runs Allrun there, streams progress and
    copies the results back next to the case on Windows."""

    STAGES = ('blockMesh', 'decomposePar', 'mesh', 'snappyHexMesh', 'checkMesh', 'init', 'solve', 'done')

    def __init__(self, env, case_dir, name, iters, log=print):
        self.env, self.case_dir, self.name, self.iters, self.log = env, case_dir, name, iters, log
        self.proc = None
        self.stage = 'starting'
        self.it = 0
        self.mesh_cells = 0
        self.error = None
        self.done = False
        self.stopped = False
        self.notes = []
        self.tail = []
        self.start_time = None
        self.solve_start = None

    @property
    def wsl_case(self):
        return "$HOME/slipstream_openfoam/%s" % self.name

    def _bash(self, script):
        return ['wsl', '-d', self.env['distro'], '--exec', 'bash', '-c', script]

    def start(self):
        src = wsl_path(self.case_dir)
        script = (
            "source %(rc)s > /dev/null 2>&1 || { echo 'SLIPSTREAM failed=openfoam-env'; exit 1; }; "
            "set -o pipefail; mkdir -p %(dst)s; rm -rf %(dst)s/system %(dst)s/0.orig %(dst)s/constant/triSurface %(dst)s/Allrun; "
            "cp -r '%(src)s/system' '%(src)s/0.orig' '%(src)s/Allrun' '%(src)s/slipstream.txt' %(dst)s/ || exit 1; "
            "mkdir -p %(dst)s/constant && cp -r '%(src)s/constant/.' %(dst)s/constant/ || exit 1; "
            "chmod +x %(dst)s/Allrun; %(dst)s/Allrun; rc=$?; "
            "cd %(dst)s; rm -rf '%(src)s/postProcessing' '%(src)s/logs'; mkdir -p '%(src)s/logs'; "
            "cp -r postProcessing '%(src)s/' 2>/dev/null; cp log.* '%(src)s/logs/' 2>/dev/null; exit $rc"
        ) % dict(rc=self.env['bashrc'], dst=self.wsl_case, src=src)
        self.start_time = time.time()
        self.proc = subprocess.Popen(self._bash(script), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     creationflags=CREATE_NO_WINDOW, bufsize=0)
        threading.Thread(target=self._read, daemon=True).start()

    def _read(self):
        for raw in iter(self.proc.stdout.readline, b''):
            line = raw.decode('utf-8', 'replace').rstrip()
            if not line:
                continue
            self.tail = (self.tail + [line])[-40:]
            if line.startswith('SLIPSTREAM '):
                body = line[11:]
                if body.startswith('stage='):
                    self.stage = body[6:]
                    if self.stage == 'solve':
                        self.solve_start = time.time()
                elif body.startswith('step='):
                    self.stage = body[5:]
                elif body.startswith('failed=') and not self.stopped:  # a stopped step reports failure too
                    self.error = "OpenFOAM step '%s' failed" % body[7:]
                elif body.startswith('note='):
                    self.notes.append(body[5:])
                elif body.startswith('mesh '):
                    m = re.search(r'cells:\s*(\d+)', body)
                    if m:
                        self.mesh_cells = int(m.group(1))
                self.log(line)
            elif line.startswith('Time = '):
                try:
                    self.it = int(float(line[7:].strip()))
                except ValueError:
                    pass
            elif 'FOAM FATAL' in line or 'FOAM aborting' in line:
                self.error = self.error or "OpenFOAM stopped with an error"
        self.proc.wait()
        if self.proc.returncode != 0 and not self.stopped and not self.error:
            self.error = "OpenFOAM run failed (exit code %d)" % self.proc.returncode
        if self.error:
            self.error += ":\n" + "\n".join(self.tail[-15:])
        self.done = True

    @property
    def progress(self):
        """Rough overall progress: meshing ~35 %, solving ~65 %."""
        order = {'blockMesh': 0.01, 'decomposePar': 0.02, 'mesh': 0.03, 'snappyHexMesh': 0.05, 'checkMesh': 0.33,
                 'init': 0.34, 'potentialFoam': 0.34, 'solve': 0.35, 'done': 1.0}
        if self.stage == 'solve':
            return 0.35 + 0.65 * min(1.0, self.it / max(1, self.iters))
        if self.stage in ('mesh', 'snappyHexMesh'):
            return max(order.get(self.stage, 0.0), getattr(self, 'mesh_progress', 0.0))
        return order.get(self.stage, 0.0)

    def eta(self):
        if self.stage != 'solve' or not self.solve_start or self.it < 20:
            return None
        rate = self.it / max(1e-6, time.time() - self.solve_start)
        return (self.iters - self.it) / max(rate, 1e-9)

    def mesh_phase(self):
        """Progress inside snappyHexMesh from its log (refinement 5-15 %, snapping 15-22 %, layers 22-33 %)."""
        code, out = _run(self._bash("grep -E 'refinement iteration|Morph iteration|Layer addition iteration|Finished meshing' "
                                    "%s/log.snappyHexMesh | tail -n 1" % self.wsl_case), timeout=20)
        line = out.strip()
        if 'Finished meshing' in line:
            self.mesh_progress = 0.33
        elif 'Layer addition iteration' in line:
            m = re.search(r'iteration (\d+)', line)
            self.mesh_progress = 0.22 + 0.11 * min(1.0, (int(m.group(1)) if m else 0) / 30.0)
        elif 'Morph iteration' in line:
            self.mesh_progress = max(getattr(self, 'mesh_progress', 0.15), 0.15)
        elif 'refinement iteration' in line:
            self.mesh_progress = max(getattr(self, 'mesh_progress', 0.05), 0.08)
        self.mesh_detail = line[:80]

    def fetch_coefficients(self):
        """Copy the force-coefficient history (written in WSL) next to the case on Windows, for live numbers."""
        _run(self._bash("mkdir -p '%(src)s/postProcessing' && cp -r %(dst)s/postProcessing/forceCoeffs1 '%(src)s/postProcessing/' 2>/dev/null"
                        % dict(src=wsl_path(self.case_dir), dst=self.wsl_case)), timeout=30)

    def stop(self):
        """While solving: ask simpleFoam to write and finish (results are kept). While meshing: abort."""
        self.stopped = True
        if self.stage == 'solve':
            _run(self._bash("sed -i 's/^stopAt .*/stopAt          writeNow;/' %s/system/controlDict" % self.wsl_case))
        else:
            self.kill()

    def kill(self):
        _run(self._bash("pkill -f 'snappyHexMesh|simpleFoam|potentialFoam|blockMesh|decomposePar|checkMesh|mpirun'"))
        try:
            self.proc.kill()
        except Exception:
            pass


# ====================================================================================================== results
def _latest_dir(path):
    if not os.path.isdir(path):
        return None
    times = []
    for d in os.listdir(path):
        try:
            times.append((float(d), d))
        except ValueError:
            pass
    return os.path.join(path, max(times)[1]) if times else None


def read_coefficients(case_dir):
    """forceCoeffs history: dict(column name -> array), from postProcessing/forceCoeffs1/<t>/*.dat."""
    base = os.path.join(case_dir, 'postProcessing', 'forceCoeffs1')
    if not os.path.isdir(base):
        return {}
    cols, rows = None, []
    for t in sorted(os.listdir(base), key=lambda s: float(s) if re.match(r'^[\d.eE+-]+$', s) else 0.0):
        d = os.path.join(base, t)
        for fn in sorted(os.listdir(d)):
            if not fn.endswith('.dat') or 'coefficient' not in fn and 'forceCoeffs' not in fn:
                continue
            with open(os.path.join(d, fn), encoding='utf-8', errors='replace') as f:
                for line in f:
                    s = line.strip()
                    if not s:
                        continue
                    if s.startswith('#'):
                        toks = s.lstrip('#').split()
                        if toks and toks[0] == 'Time':
                            cols = toks
                        continue
                    vals = s.replace('(', ' ').replace(')', ' ').split()
                    try:
                        rows.append([float(v) for v in vals])
                    except ValueError:
                        pass
    if not rows or not cols:
        return {}
    n = min(len(cols), min(len(r) for r in rows))
    A = np.array([r[:n] for r in rows])
    return {c: A[:, i] for i, c in enumerate(cols[:n])}


def coefficient_stats(coeffs, area, avg_from=0.7):
    """Cd, Cl, Cs (on the model's frontal area) averaged over the last 30 % of iterations, with a standard error
    from block averages and the drift between the two halves of the window."""
    if 'Cd' not in coeffs or len(coeffs['Cd']) < 10:
        return None
    t = coeffs['Time']
    sel = t >= avg_from * t.max()
    if sel.sum() < 5:
        sel = np.arange(len(t)) >= len(t) // 2
    out = {}
    for key in ('Cd', 'Cl', 'Cs'):
        v = coeffs.get(key)
        out[key] = v[sel] / area if v is not None else np.zeros(int(sel.sum()))
    def se(v):
        k = max(2, min(10, len(v) // 20))
        b = np.array_split(v, k)
        m = np.array([x.mean() for x in b])
        return float(m.std(ddof=1) / np.sqrt(len(m))) if len(m) > 1 else 0.0
    cd = out['Cd']
    h = len(cd) // 2
    drift = abs(cd[h:].mean() - cd[:h].mean()) / max(abs(cd.mean()), 1e-9) if h > 2 else 0.0
    return dict(cd=float(cd.mean()), cl=float(out['Cl'].mean()), cs=float(out['Cs'].mean()),
                se=(se(cd), se(out['Cl'])), drift=float(drift), iters=int(t.max()))


def _read_columns(path):
    """Numeric table with an optional '#' header; returns (names or None, array)."""
    names, rows = None, []
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                toks = s.lstrip('#').split()
                if toks:
                    names = toks
                continue
            try:
                rows.append([float(v) for v in s.replace('(', ' ').replace(')', ' ').split()])
            except ValueError:
                pass
    if not rows:
        return names, np.zeros((0, 0))
    n = min(len(r) for r in rows)
    return names, np.array([r[:n] for r in rows])


def read_surface_pressure(case_dir):
    """Face-centre points (OpenFOAM axes) and kinematic pMean on the car patches."""
    d = _latest_dir(os.path.join(case_dir, 'postProcessing', 'surfacesCar'))
    if not d:
        return None, None
    best = None
    for root, _, files in os.walk(d):
        for fn in files:
            if not fn.endswith('.raw'):
                continue
            names, A = _read_columns(os.path.join(root, fn))
            if A.ndim != 2 or A.shape[1] < 4:
                continue  # geometry only (no field yet)
            names = names if names and len(names) == A.shape[1] else ['x', 'y', 'z'] + [
                n for n in ('pMean', 'p') if n in fn][:A.shape[1] - 3]
            for score, key in ((2, 'pMean'), (1, 'p')):  # time average first, else the last iteration
                if key in names[3:] and (best is None or score > best[0]):
                    best = (score, A[:, :3], A[:, names.index(key)])
    return (best[1], best[2]) if best else (None, None)


def read_grid(case_dir, grid):
    """Velocity and pressure sampled on the regular grid -> FluidX3D-style field (D, H, W, 4) in tunnel axes
    [u_flow, u_up, u_across, rho-like] with u scaled to u0 = 0.1 per freestream speed, plus a solid mask
    (points OpenFOAM could not find: inside the car)."""
    d = _latest_dir(os.path.join(case_dir, 'postProcessing', 'gridSample'))
    if not d:
        return None, None
    found = {}  # field name -> (points, values)
    width = {'U': 3, 'UMean': 3, 'p': 1, 'pMean': 1}
    for root, _, files in os.walk(d):
        for fn in files:
            path = os.path.join(root, fn)
            names, A = _read_columns(path)
            if A.ndim != 2 or A.shape[1] < 4:
                continue
            toks = [t for t in os.path.splitext(fn)[0].split('_') if t in width]
            layouts = []
            if names and len(names) == A.shape[1] and all(n in width or n in 'xyz' for n in names):
                layouts.append([n for n in names[3:]])
            layouts += [toks, [t for t in toks if width[t] == 1] + [t for t in toks if width[t] == 3]]
            for lay in layouts:
                if lay and 3 + sum(width[t] for t in lay) == A.shape[1]:
                    c = 3
                    for t in lay:
                        found.setdefault(t, (A[:, :3], A[:, c:c + width[t]] if width[t] == 3 else A[:, c]))
                        c += width[t]
                    break
    U = found.get('UMean') or found.get('U')
    p = found.get('pMean') or found.get('p')
    if U is None:
        return None, None
    h, o, n = grid['h'], grid['origin'], grid['n']
    nx, ny, nz = (int(v) for v in n)
    field = np.zeros((ny, nz, nx, 4))  # tunnel order: [across][up][flow]
    solid = np.ones((ny, nz, nx), dtype=bool)
    field[..., 3] = 1.0
    V = grid['V']
    u0 = 0.1

    def idx(X):
        ijk = np.floor((X - o) / h).astype(int)
        ok = np.all((ijk >= 0) & (ijk < np.array([nx, ny, nz])), axis=1)
        return ijk, ok

    X, Uv = U
    ijk, ok = idx(X)
    i, j, k = ijk[ok, 0], ijk[ok, 1], ijk[ok, 2]
    a = ny - 1 - j  # tunnel 'across' runs opposite to OpenFOAM y
    field[a, k, i, 0] = Uv[ok, 0] / V * u0
    field[a, k, i, 1] = Uv[ok, 2] / V * u0
    field[a, k, i, 2] = -Uv[ok, 1] / V * u0
    solid[a, k, i] = False
    if p is not None:
        Xp, pv = p
        ijk, ok = idx(Xp)
        i, j, k = ijk[ok, 0], ijk[ok, 1], ijk[ok, 2]
        cp = pv[ok] / (0.5 * V * V)
        field[ny - 1 - j, k, i, 3] = 1.0 + 3.0 * cp * 0.5 * u0 * u0  # same convention as FluidX3D: Cp=(rho-1)/3/(u0^2/2)
    return field, solid
