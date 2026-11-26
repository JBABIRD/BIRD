# SPDX-License-Identifier: MIT
# Field sampling, streamline tracing, surface pressure and slices (grid units, no Blender dependency).

import numpy as np

# colour ramps from Slipstream
RAIN = [(20, 30, 160), (30, 120, 240), (30, 210, 230), (60, 210, 80), (230, 230, 40), (245, 130, 20), (220, 30, 30)]
SWIRL = [(40, 110, 255), (25, 45, 90), (12, 14, 20), (90, 30, 30), (255, 80, 60)]


def ramp(v, stops=RAIN):
    """Map values in [0, 1] to RGB (n, 3) floats in [0, 1] (sRGB values of the original ramp)."""
    st = np.asarray(stops, dtype=np.float64) / 255.0
    v = np.clip(np.asarray(v, dtype=np.float64), 0, 1) * (len(st) - 1)
    k = np.minimum(len(st) - 2, v.astype(int))
    u = (v - k)[:, None]
    return st[k] * (1 - u) + st[k + 1] * u


def srgb_to_linear(c):
    c = np.asarray(c)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def sample(field, pts):
    """Trilinear sample of a (D, H, W, C) cell-centred field at (n, 3) grid positions (x, y, z)."""
    D, H, W, C = field.shape
    p = np.asarray(pts, dtype=np.float64) - 0.5
    fx = np.clip(p[:, 0], 0, W - 1.001)
    fy = np.clip(p[:, 1], 0, H - 1.001)
    fz = np.clip(p[:, 2], 0, D - 1.001)
    i, j, k = fx.astype(int), fy.astype(int), fz.astype(int)
    a, b, c = fx - i, fy - j, fz - k
    out = np.zeros((len(p), C))
    for dz in (0, 1):
        wz = c if dz else 1 - c
        for dy in (0, 1):
            wy = b if dy else 1 - b
            for dx in (0, 1):
                wx = a if dx else 1 - a
                out += (wx * wy * wz)[:, None] * field[k + dz, j + dy, i + dx]
    return out


def is_solid(solid, pts):
    D, H, W = solid.shape
    p = np.floor(pts).astype(int)
    inside = (p[:, 0] >= 0) & (p[:, 1] >= 0) & (p[:, 2] >= 0) & (p[:, 0] < W) & (p[:, 1] < H) & (p[:, 2] < D)
    out = np.zeros(len(p), dtype=bool)
    q = p[inside]
    out[inside] = solid[q[:, 2], q[:, 1], q[:, 0]]
    return out


def rake(box, W, H, D, ny=10, nz=14, spread=0.7, x0=1.2):
    """Seed points on a rectangle in front of the model (like Slipstream's rake)."""
    cy = (box['ymin'] + box['ymax']) / 2
    hy = (box['ymax'] - box['ymin']) * spread + 2
    cz = (box['zmin'] + box['zmax']) / 2
    hz = (box['zmax'] - box['zmin']) * spread + 2
    y0, y1 = max(0.6, cy - hy), min(H - 0.6, cy + hy)
    z0, z1 = max(0.6, cz - hz), min(D - 0.6, cz + hz)
    a, b = np.meshgrid((np.arange(ny) + 0.5) / ny, (np.arange(nz) + 0.5) / nz, indexing='ij')
    ys = y0 + a.ravel() * (y1 - y0)
    zs = z0 + b.ravel() * (z1 - z0)
    return np.stack([np.full(ys.size, x0), ys, zs], axis=1)


def trace_streamlines(field, solid, seeds, h=0.8, max_steps=700):
    """Midpoint (RK2) tracing of all seeds at once with a fixed arc-length step h (cells).
    Returns a list of (points (n, 3), speed (n,)) in grid units."""
    D, H, W, _ = field.shape
    vel = field[..., :3]
    n = len(seeds)
    pos = np.array(seeds, dtype=np.float64)
    alive = np.ones(n, dtype=bool)
    paths = [[p.copy()] for p in pos]
    speeds = [[0.0] for _ in range(n)]
    for _ in range(max_steps):
        idx = np.flatnonzero(alive)
        if idx.size == 0:
            break
        p = pos[idx]
        v1 = sample(vel, p)
        m1 = np.linalg.norm(v1, axis=1)
        ok = m1 > 1e-5
        mid = p + v1 / np.where(ok, m1, 1)[:, None] * (h * 0.5)
        v2 = sample(vel, mid)
        m2 = np.linalg.norm(v2, axis=1)
        ok &= m2 > 1e-5
        nxt = p + v2 / np.where(m2 > 1e-5, m2, 1)[:, None] * h
        ok &= (nxt[:, 0] < W - 1) & (nxt[:, 1] >= 0) & (nxt[:, 1] < H) & (nxt[:, 2] >= 0) & (nxt[:, 2] < D)
        ok &= ~is_solid(solid, nxt)
        for k, i in enumerate(idx):
            if speeds[i][0] == 0.0 and len(speeds[i]) == 1:
                speeds[i][0] = m1[k]
            if ok[k]:
                paths[i].append(nxt[k])
                speeds[i].append(m2[k])
        pos[idx[ok]] = nxt[ok]
        alive[idx[~ok]] = False
    return [(np.array(P), np.array(S)) for P, S in zip(paths, speeds) if len(P) > 2]


def surface_cp(field, solid, pts, normals, u0):
    """Pressure coefficient just outside the surface at each vertex (grid units)."""
    p = np.asarray(pts, dtype=np.float64)
    nrm = np.asarray(normals, dtype=np.float64)
    nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1), 1e-12)[:, None]
    d = np.full(len(p), 1.2)
    for _ in range(4):  # step outwards until the probe leaves the voxel body (max ~4 cells)
        q = p + nrm * d[:, None]
        inside = is_solid(solid, q) & (d < 4)
        if not inside.any():
            break
        d[inside] += 0.8
    q = p + nrm * d[:, None]
    rho = sample(field[..., 3:4], q)[:, 0]
    return (rho - 1.0) / 3.0 / (0.5 * u0 * u0)


def slice_values(field, solid, axis, k, mode, u0):
    """2D slice through the field. axis 'side' -> plane at z=k (W x H), 'top' -> plane at y=k (W x D).
    mode: 'SPEED' (|u|/u0), 'PRESSURE' (Cp) or 'SWIRL' (vorticity normal to the plane, / u0).
    Returns (values (rows, W), solid mask)."""
    if axis == 'SIDE':
        F = field[k]  # (H, W, 4)
        S = solid[k]
    else:
        F = field[:, k]  # (D, W, 4)
        S = solid[:, k]
    if mode == 'SPEED':
        v = np.linalg.norm(F[..., :3], axis=-1) / u0
    elif mode == 'PRESSURE':
        v = (F[..., 3] - 1.0) / 3.0 / (0.5 * u0 * u0)
    else:
        a = F[..., 1] if axis == 'SIDE' else F[..., 2]  # in-plane component across rows
        b = F[..., 0]
        # curl normal to plane: d(a)/dx - d(ux)/d(row)
        v = (np.gradient(a, axis=1) - np.gradient(b, axis=0)) / u0
        if axis == 'TOP':
            v = -v
    return v, S


def fill_solid_2d(vals, solid, max_iter=400):
    """Give solid cells of a 2D slice the average of their already-known neighbours, layer by layer from the
    surface inwards, so slice colours run right up to (and under) the body instead of leaving a stair-step gap."""
    v = np.array(vals, dtype=np.float64)
    known = ~np.asarray(solid, dtype=bool) & np.isfinite(v)
    if known.all() or not known.any():
        return np.nan_to_num(v)
    v[~known] = 0.0
    for _ in range(max_iter):
        todo = ~known
        if not todo.any():
            break
        acc = np.zeros_like(v)
        cnt = np.zeros_like(v)
        for sl_dst, sl_src in (((slice(1, None), slice(None)), (slice(None, -1), slice(None))),
                               ((slice(None, -1), slice(None)), (slice(1, None), slice(None))),
                               ((slice(None), slice(1, None)), (slice(None), slice(None, -1))),
                               ((slice(None), slice(None, -1)), (slice(None), slice(1, None)))):
            k = known[sl_src]
            acc[sl_dst] += np.where(k, v[sl_src], 0.0)
            cnt[sl_dst] += k
        new = todo & (cnt > 0)
        if not new.any():
            break
        v[new] = acc[new] / cnt[new]
        known |= new
    return v
