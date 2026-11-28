# SPDX-License-Identifier: MIT
# Voxelizer and wall-distance (Bouzidi q) pass, vectorized NumPy ports of the Slipstream versions.
# Triangles are given in grid units: x along the flow [0, W), y up [0, H), z across [0, D).

import numpy as np
from .lbm import EX, EY, EZ

_CHUNK = 4_000_000  # candidate elements per batch (keeps memory bounded)


def _expand(counts):
    """For per-item counts, return (item index, local index) of every expanded element."""
    counts = np.asarray(counts, dtype=np.int64)
    total = int(counts.sum())
    item = np.repeat(np.arange(counts.size), counts)
    start = np.cumsum(counts) - counts
    local = np.arange(total, dtype=np.int64) - np.repeat(start, counts)
    return item, local


def _batches(counts, limit=_CHUNK):
    """Split item ranges so each batch expands to at most ~limit elements."""
    out = []
    s = 0
    acc = 0
    for k, c in enumerate(counts):
        if acc + c > limit and k > s:
            out.append((s, k))
            s, acc = k, 0
        acc += int(c)
    out.append((s, len(counts)))
    return out


def fill_part(T, W, H, D, solid):
    """Ray-parity fill along x for one closed part. T: (n, 3, 3) triangles."""
    if len(T) == 0:
        return
    y0, z0 = T[:, 0, 1], T[:, 0, 2]
    y1, z1 = T[:, 1, 1], T[:, 1, 2]
    y2, z2 = T[:, 2, 1], T[:, 2, 2]
    det = (y1 - y0) * (z2 - z0) - (y2 - y0) * (z1 - z0)
    keep = np.abs(det) >= 1e-12
    T, det = T[keep], det[keep]
    if len(T) == 0:
        return
    ys, zs = T[:, :, 1], T[:, :, 2]
    ya = np.maximum(0, np.ceil(ys.min(1) - 0.5)).astype(np.int64)
    yb = np.minimum(H - 1, np.floor(ys.max(1) - 0.5)).astype(np.int64)
    za = np.maximum(0, np.ceil(zs.min(1) - 0.5)).astype(np.int64)
    zb = np.minimum(D - 1, np.floor(zs.max(1) - 0.5)).astype(np.int64)
    ny = np.clip(yb - ya + 1, 0, None)
    nz = np.clip(zb - za + 1, 0, None)
    counts = ny * nz
    cols, xs = [], []
    for a, b in _batches(counts):
        t_local, k = _expand(counts[a:b])
        t = t_local + a
        if t.size == 0:
            continue
        yi = ya[t] + k // nz[t]
        zi = za[t] + k % nz[t]
        yc = yi + 0.5 + 1.3e-5
        zc = zi + 0.5 + 2.7e-5
        Ty0, Tz0 = T[t, 0, 1], T[t, 0, 2]
        Ty1, Tz1 = T[t, 1, 1], T[t, 1, 2]
        Ty2, Tz2 = T[t, 2, 1], T[t, 2, 2]
        dt = det[t]
        b1 = ((yc - Ty0) * (Tz2 - Tz0) - (Ty2 - Ty0) * (zc - Tz0)) / dt
        b2 = ((Ty1 - Ty0) * (zc - Tz0) - (yc - Ty0) * (Tz1 - Tz0)) / dt
        ok = (b1 >= 0) & (b2 >= 0) & (b1 + b2 <= 1)
        t, b1, b2, yi, zi = t[ok], b1[ok], b2[ok], yi[ok], zi[ok]
        xh = T[t, 0, 0] + b1 * (T[t, 1, 0] - T[t, 0, 0]) + b2 * (T[t, 2, 0] - T[t, 0, 0])
        cols.append(yi + H * zi)
        xs.append(xh)
    if not cols:
        return
    col = np.concatenate(cols)
    xh = np.concatenate(xs)
    order = np.lexsort((xh, col))
    col, xh = col[order], xh[order]
    n = col.size
    if n < 2:
        return
    first = np.r_[True, col[1:] != col[:-1]]
    gstart = np.maximum.accumulate(np.where(first, np.arange(n), 0))
    rank = np.arange(n) - gstart
    p = np.flatnonzero((rank % 2 == 0)[:-1] & (col[1:] == col[:-1]))
    xa = np.maximum(1, np.ceil(xh[p] - 0.5)).astype(np.int64)
    xb = np.minimum(W - 3, np.floor(xh[p + 1] - 0.5)).astype(np.int64)
    ok = xa <= xb
    p, xa, xb = p[ok], xa[ok], xb[ok]
    diff = np.zeros((H * D, W + 1), dtype=np.int32)
    np.add.at(diff, (col[p], xa), 1)
    np.add.at(diff, (col[p], xb + 1), -1)
    inside = np.cumsum(diff, axis=1)[:, :W] > 0
    solid |= inside.reshape(D, H, W)


def splat_surface(T, W, H, D, solid):
    """Mark every cell the surface passes through, so thin parts (stems, wings, mirrors) stay solid."""
    if len(T) == 0:
        return
    a = T[:, 0]
    b = T[:, 1] - a
    c = T[:, 2] - a
    e = np.maximum(np.maximum(np.linalg.norm(b, axis=1), np.linalg.norm(c, axis=1)), np.linalg.norm(b - c, axis=1))
    n = np.clip(np.ceil(e / 0.6), 1, 400).astype(np.int64)
    counts = (n + 1) * (n + 1)
    for s, t_end in _batches(counts):
        t_local, k = _expand(counts[s:t_end])
        t = t_local + s
        nn = n[t]
        i = k // (nn + 1)
        j = k % (nn + 1)
        ok = i + j <= nn
        t, i, j, nn = t[ok], i[ok], j[ok], nn[ok]
        u = (i / nn)[:, None]
        w = (j / nn)[:, None]
        p = a[t] + u * b[t] + w * c[t]
        x = p[:, 0].astype(np.int64)
        y = p[:, 1].astype(np.int64)
        z = p[:, 2].astype(np.int64)
        ok = (x >= 1) & (x <= W - 3) & (y >= 0) & (y < H) & (z >= 0) & (z < D)
        solid[z[ok], y[ok], x[ok]] = True


def link_fractions(T, solid, W, H, D):
    """For every fluid->solid lattice link, the fraction q of the link from the fluid cell centre to the surface.
    Returns dict(c=flat fluid cell, o=direction fluid->solid, q=fraction or -1 if no triangle was found)."""
    sflat = solid.ravel()
    sidx = np.flatnonzero(sflat)
    sx = sidx % W
    sy = (sidx // W) % H
    sz = sidx // (W * H)
    Lc, Lo = [], []
    for o in range(1, 19):
        fx, fy, fz = sx - EX[o], sy - EY[o], sz - EZ[o]
        ok = (fx >= 0) & (fy >= 0) & (fz >= 0) & (fx < W) & (fy < H) & (fz < D)
        c = fx[ok] + W * (fy[ok] + H * fz[ok])
        c = c[~sflat[c]]
        Lc.append(c)
        Lo.append(np.full(c.size, o, dtype=np.int64))
    c_all = np.concatenate(Lc) if Lc else np.zeros(0, np.int64)
    o_all = np.concatenate(Lo) if Lo else np.zeros(0, np.int64)
    q_all = np.full(c_all.size, -1.0, dtype=np.float32)
    if c_all.size == 0 or len(T) == 0:
        return {'c': c_all, 'o': o_all, 'q': q_all}

    # bin triangles into the cells their bounding box touches
    lo = np.floor(T.min(axis=1)).astype(np.int64)
    hi = np.floor(T.max(axis=1)).astype(np.int64)
    lo = np.maximum(lo, 0)
    hi = np.minimum(hi, np.array([W - 1, H - 1, D - 1]))
    span = np.clip(hi - lo + 1, 0, None)
    counts = span[:, 0] * span[:, 1] * span[:, 2]
    keys, tris = [], []
    for a, b in _batches(counts):
        t_local, k = _expand(counts[a:b])
        t = t_local + a
        sxs, sys_ = span[t, 0], span[t, 1]
        x = lo[t, 0] + k % sxs
        y = lo[t, 1] + (k // sxs) % sys_
        z = lo[t, 2] + k // (sxs * sys_)
        keys.append(x + W * (y + H * z))
        tris.append(t)
    keys = np.concatenate(keys)
    tris = np.concatenate(tris)
    order = np.argsort(keys, kind='stable')
    keys, tris = keys[order], tris[order]

    v0 = T[:, 0]
    e1 = T[:, 1] - v0
    e2 = T[:, 2] - v0
    best = np.full(c_all.size, 2.0)
    E = np.stack([EX, EY, EZ], axis=1)

    # candidate cells along each link: fluid cell, solid cell and (for diagonals) the cells between
    cand = [c_all, c_all + EX[o_all] + W * (EY[o_all] + H * EZ[o_all])]
    for comp, mul in ((EX, 1), (EY, W), (EZ, W * H)):
        d = comp[o_all]
        cand.append(np.where(d != 0, c_all + d * mul, -1))
    link_ids = np.arange(c_all.size)
    for cc in cand:
        valid = cc >= 0
        lid = link_ids[valid]
        cells = cc[valid]
        start = np.searchsorted(keys, cells, 'left')
        stop = np.searchsorted(keys, cells, 'right')
        cnt = stop - start
        for a, b in _batches(cnt):
            li, k = _expand(cnt[a:b])
            li = li + a
            if li.size == 0:
                continue
            t = tris[start[li] + k]
            L = lid[li]
            c = c_all[L]
            ox = (c % W) + 0.5
            oy = ((c // W) % H) + 0.5
            oz = (c // (W * H)) + 0.5
            dvec = E[o_all[L]].astype(np.float64)
            # Moller-Trumbore
            E1, E2 = e1[t], e2[t]
            p = np.cross(dvec, E2)
            det = np.einsum('ij,ij->i', E1, p)
            okd = np.abs(det) >= 1e-12
            inv = np.where(okd, 1.0 / np.where(okd, det, 1.0), 0.0)
            s = np.stack([ox, oy, oz], axis=1) - v0[t]
            u = np.einsum('ij,ij->i', s, p) * inv
            qv = np.cross(s, E1)
            v = np.einsum('ij,ij->i', dvec, qv) * inv
            r = np.einsum('ij,ij->i', E2, qv) * inv
            hit = okd & (u >= -1e-7) & (u <= 1 + 1e-7) & (v >= -1e-7) & (u + v <= 1 + 1e-7) & (r >= -1e-6) & (r <= 1.5)
            np.minimum.at(best, L[hit], r[hit])
    found = best <= 1.5
    q_all[found] = np.clip(best[found], 0.0, 1.0)
    return {'c': c_all, 'o': o_all, 'q': q_all}


def voxelize(parts, W, H, D, keep_thin=True):
    """parts: list of (n, 3, 3) triangle arrays in grid units (one per closed mesh).
    Returns solid (D, H, W) bool, links dict, frontal area (cells) and bounding box of the solid."""
    solid = np.zeros((D, H, W), dtype=bool)
    for T in parts:
        fill_part(T, W, H, D, solid)
        if keep_thin:
            splat_surface(T, W, H, D, solid)
    allT = np.concatenate(parts) if parts else np.zeros((0, 3, 3))
    links = link_fractions(allT, solid, W, H, D)
    proj = solid.any(axis=2)  # (D, H) occupancy seen along the flow
    frontal = int(proj.sum())
    if solid.any():
        zz, yy, xx = np.nonzero(solid)
        box = dict(xmin=int(xx.min()), xmax=int(xx.max()) + 1, ymin=int(yy.min()), ymax=int(yy.max()) + 1,
                   zmin=int(zz.min()), zmax=int(zz.max()) + 1)
    else:
        box = None
    return solid, links, frontal, box


def _dilate(mask, r):
    """Cube dilation by r cells (separable, along each axis)."""
    out = mask.copy()
    for ax in range(3):
        a = out.copy()
        for k in range(1, r + 1):
            sl_d = [slice(None)] * 3
            sl_s = [slice(None)] * 3
            sl_d[ax], sl_s[ax] = slice(k, None), slice(None, -k)
            out[tuple(sl_d)] |= a[tuple(sl_s)]
            sl_d[ax], sl_s[ax] = slice(None, -k), slice(k, None)
            out[tuple(sl_d)] |= a[tuple(sl_s)]
    return out


def robust_solid(T, dims, sample=0.35, margin=2, supersample=2, close=0):
    """Like _robust_solid_single, but voxelized at `supersample`x resolution and reduced by majority vote, which
    shrinks the half-cell thickening of the surface marking to about 1/(2*supersample) of a cell."""
    k = int(max(1, supersample))
    dims = np.asarray(dims, dtype=np.int64)
    P = T.reshape(-1, 3)
    lo = np.maximum(np.floor(P.min(0)).astype(np.int64) - margin, 0)
    hi = np.minimum(np.ceil(P.max(0)).astype(np.int64) + margin, dims)
    if k == 1:
        return _robust_solid_single(T, dims, sample, margin, close=close)
    size = hi - lo
    fine_lo, fine_mask, info = _robust_solid_single((T - lo) * k, size * k, sample, 0, box=(np.zeros(3, np.int64), size * k),
                                                    close=close)
    full = np.zeros(tuple(size * k), dtype=bool)
    sl = tuple(slice(int(a), int(a) + int(n)) for a, n in zip(fine_lo, fine_mask.shape))
    full[sl] = fine_mask
    sx, sy, sz = (int(v) for v in size)
    frac = full.reshape(sx, k, sy, k, sz, k).mean(axis=(1, 3, 5))
    solid = frac >= 0.5
    info = dict(info, solid_cells=int(solid.sum()), supersample=k)
    return lo, solid, info


def _robust_solid_single(T, dims, sample=0.35, margin=2, box=None, close=0):
    """Solid mask for any triangle input (triangle soup, overlapping parts, interior surfaces, open seams smaller
    than a cell): mark every cell the surface touches, flood-fill the outside air from the borders of the model's
    bounding box, and call everything the air cannot reach solid.

    T    : (n, 3, 3) triangles in grid units (cell i has its centre at i + 0.5), any axis order
    dims : grid size in the same axis order
    Returns (origin (3,) int, mask (sx, sy, sz) bool indexed [a0][a1][a2] in the input axis order, info dict)."""
    dims = np.asarray(dims, dtype=np.int64)
    P = T.reshape(-1, 3)
    if box is not None:
        lo, hi = box
    else:
        lo = np.maximum(np.floor(P.min(0)).astype(np.int64) - margin, 0)
        hi = np.minimum(np.ceil(P.max(0)).astype(np.int64) + margin, dims)
    size = hi - lo
    surf = np.zeros(tuple(size), dtype=bool)
    Tl = T - lo
    a = Tl[:, 0]
    b = Tl[:, 1] - a
    c = Tl[:, 2] - a
    e = np.maximum(np.maximum(np.linalg.norm(b, axis=1), np.linalg.norm(c, axis=1)), np.linalg.norm(b - c, axis=1))
    n = np.clip(np.ceil(e / sample), 1, 2000).astype(np.int64)
    counts = (n + 1) * (n + 1)
    for s, t_end in _batches(counts):
        t_local, k = _expand(counts[s:t_end])
        t = t_local + s
        nn = n[t]
        i = k // (nn + 1)
        j = k % (nn + 1)
        ok = i + j <= nn
        t, i, j, nn = t[ok], i[ok], j[ok], nn[ok]
        p = a[t] + (i / nn)[:, None] * b[t] + (j / nn)[:, None] * c[t]
        q = np.floor(p).astype(np.int64)
        q = np.clip(q, 0, size - 1)
        surf[q[:, 0], q[:, 1], q[:, 2]] = True
    # flood the outside air from the box borders through cells the surface does not touch. With close > 0 the
    # surface is thickened first (seals panel gaps and small holes up to ~2*close cells), and the outside air is
    # grown back by the same amount afterwards so the outer shape stays where it was ("morphological closing").
    free = ~(_dilate(surf, close) if close > 0 else surf)
    ext = np.zeros_like(surf)
    for ax in range(3):
        for idx in (0, -1):
            sl = [slice(None)] * 3
            sl[ax] = idx
            ext[tuple(sl)] = free[tuple(sl)]
    iters = 0
    while True:
        iters += 1
        grow = ext.copy()
        grow[1:] |= ext[:-1]
        grow[:-1] |= ext[1:]
        grow[:, 1:] |= ext[:, :-1]
        grow[:, :-1] |= ext[:, 1:]
        grow[:, :, 1:] |= ext[:, :, :-1]
        grow[:, :, :-1] |= ext[:, :, 1:]
        grow &= free
        if np.array_equal(grow, ext):
            break
        ext = grow
    if close > 0:
        ext = _dilate(ext, close) & ~surf
    solid = ~ext
    info = dict(surface_cells=int(surf.sum()), solid_cells=int(solid.sum()), close=int(close),
                enclosed_cells=int((solid & ~surf).sum()), iterations=iters)
    return lo, solid, info


def enclosed_fill(mask):
    """Fill air pockets that have solid on all six axis sides (up, down, front, back, left, right).

    The flood fill in robust_solid calls every cell the outside air can reach "air". On imported game models the
    body often has large openings into an empty inside (open wheel arches into a missing engine bay, a grille with
    nothing behind it, an unclosed shell): the outside air then floods half the car, and no morphological closing
    can seal an opening that big. Air around a car always has at least one open side (below the floor, behind the
    tail, beside the doors), so a cell with the body on every side is inside it.
    Returns mask | enclosed (same shape, bool)."""
    mask = np.asarray(mask, dtype=bool)
    enc = np.ones_like(mask)
    for ax in range(mask.ndim):
        sl = [slice(None)] * mask.ndim
        before = np.roll(np.logical_or.accumulate(mask, axis=ax), 1, axis=ax)
        sl[ax] = 0
        before[tuple(sl)] = False
        after = np.roll(np.flip(np.logical_or.accumulate(np.flip(mask, ax), axis=ax), ax), -1, axis=ax)
        sl[ax] = -1
        after[tuple(sl)] = False
        enc &= before & after
    return mask | enc


def place_triangles(tris, rot, W, H, D, size=0.35, height=0.0, x_center=0.34):
    """Rotate world-space triangles into the tunnel frame and scale/translate them onto the grid.

    tris : (n, 3, 3) world-space triangles
    rot  : (3, 3) rotation, world -> tunnel axes (x = flow, y = up, z = across)
    size : model length along the flow as a fraction of the tunnel length
    height: gap under the model as a fraction of the tunnel height
    Returns grid triangles, the 4x4 world->grid matrix and the scale actually used (grid cells per world unit).
    """
    P = tris.reshape(-1, 3) @ rot.T
    mn, mx = P.min(0), P.max(0)
    ext = np.maximum(mx - mn, 1e-9)
    s = size * W / ext[0]
    # keep the model inside the tunnel cross-section (with a margin)
    s = min(s, (H * 0.85 - height * H - 1) / ext[1], (D * 0.85) / ext[2])
    anchor = np.array([(mn[0] + mx[0]) / 2, mn[1], (mn[2] + mx[2]) / 2])
    target = np.array([W * x_center, height * H + 0.6, D / 2])
    G = (P - anchor) * s + target
    M = np.eye(4)
    M[:3, :3] = s * rot
    M[:3, 3] = target - s * anchor
    return G.reshape(-1, 3, 3), M, s
