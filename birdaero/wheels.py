# BIRDaero - wheel detection from a car's triangles (no part names needed).
# Used by the OpenFOAM engine to give each tyre its own patch, so it can roll on the moving road.
import numpy as np


def unique_rows(pts, decimals=4):
    """np.unique(np.round(pts, decimals), axis=0), about six times faster: the rounded coordinates are packed into one
    64-bit key per point (21 bits per axis, i.e. up to ~200 m at 0.1 mm), so a plain 1-D sort does the work. Same
    rows, same (lexicographic) order."""
    pts = np.asarray(pts, dtype=np.float64)
    if len(pts) == 0:
        return pts.reshape(0, 3)
    q = np.round(pts * 10.0 ** decimals).astype(np.int64)
    q -= q.min(0)
    if q.max() >= (1 << 21):
        return np.unique(np.round(pts, decimals), axis=0)
    _, i = np.unique((q[:, 0] << 42) | (q[:, 1] << 21) | q[:, 2], return_index=True)
    return np.round(pts[i], decimals)


def detect_wheels(G, dx, contact_m=0.02):
    """Find the road wheels of a car-like model from its triangles (no part names needed).

    Where the model touches the ground, every contact patch is a tyre candidate; the tyre is then found as the
    largest circle through the mesh around that patch that stands on the ground and is covered all the way round
    (the tread). Rims, sidewall shoulders and wheel arches don't fit that test.
    G  : (n, 3, 3) triangles in tunnel grid coordinates (x flow, y up, z across); dx: metres per cell.
    Returns (wheels, info). Each wheel: dict(c=(x, y, z) centre, r=radius, z0/z1=lateral extent, all in grid
    coordinates; r_m, width_m in metres; cover = share of the tread circle found)."""
    T = np.asarray(G, dtype=np.float64) * dx  # metres
    pts = np.concatenate([T.reshape(-1, 3), ((T + np.roll(T, 1, axis=1)) / 2.0).reshape(-1, 3)])  # + edge midpoints
    pts = unique_rows(pts, 4)
    g = pts[:, 1].min()
    zmid = 0.5 * (pts[:, 2].min() + pts[:, 2].max())
    con = pts[pts[:, 1] < g + contact_m]
    wheels, rejected = [], 0
    for side in (con[con[:, 2] < zmid], con[con[:, 2] >= zmid]):
        if len(side) < 3:
            continue
        side = side[np.argsort(side[:, 0])]
        for cl in np.split(side, np.flatnonzero(np.diff(side[:, 0]) > 0.25) + 1):
            if len(cl) < 3:
                continue
            xa, xb = cl[:, 0].min(), cl[:, 0].max()
            za, zb = cl[:, 2].min(), cl[:, 2].max()
            if xb - xa > 0.5 or not (0.05 < zb - za < 0.5):  # not tyre-shaped (e.g. Ahmed body stilts, skirts)
                rejected += 1
                continue
            xc = 0.5 * (xa + xb)
            P = pts[(pts[:, 2] > za - 0.03) & (pts[:, 2] < zb + 0.03) & (np.abs(pts[:, 0] - xc) < 0.62)
                    & (pts[:, 1] < g + 1.15)]
            fit = _fit_tread(P, xc, g)
            if fit is None:
                rejected += 1
                continue
            r, cx, cy, cover, on = fit
            z0, z1 = min(za, on[:, 2].min()), max(zb, on[:, 2].max())
            wheels.append(dict(c=(cx / dx, cy / dx, 0.5 * (z0 + z1) / dx), r=r / dx, z0=z0 / dx, z1=z1 / dx,
                               cover=float(cover), r_m=float(r), width_m=float(z1 - z0)))
    wheels.sort(key=lambda w: (w['c'][0], w['c'][2]))
    return wheels, dict(contact_points=int(len(con)), rejected=rejected)


def _tread_coverage(P, cx, cy, R, tol, bins=36):
    d = np.hypot(P[:, 0] - cx, P[:, 1] - cy)
    on = np.abs(d - R) < tol
    if on.sum() < 6:
        return 0.0, on
    a = np.arctan2(P[on, 1] - cy, P[on, 0] - cx)
    idx = ((a + np.pi) / (2 * np.pi) * bins).astype(np.intp) % bins
    return np.count_nonzero(np.bincount(idx, minlength=bins)) / float(bins), on  # bincount: no sort


def _fit_tread(P, xc, g):
    if len(P) < 12:
        return None
    best_cov, best_r = 0.0, 0.0
    for R in np.arange(0.18, 0.56, 0.005):  # coarse: tyre radius 0.18-0.55 m, centre straight above the patch
        cov, _ = _tread_coverage(P, xc, g + R, R, 0.012)
        if cov > best_cov + 0.02 or (cov >= best_cov - 0.02 and cov > 0 and R > best_r):
            best_cov, best_r = max(cov, best_cov), R
    if best_cov < 0.4:
        return None
    top = (0.0, 0, None)
    for dxc in (-0.02, -0.01, 0.0, 0.01, 0.02):  # fine: radius, centre along flow, squashed tyre bottom
        for dlt in (-0.02, -0.015, -0.01, -0.005, 0.0, 0.005):
            for R in np.arange(best_r - 0.012, best_r + 0.0121, 0.002):
                cov, on = _tread_coverage(P, xc + dxc, g + R + dlt, R, 0.006)
                key = (round(cov, 3), int(on.sum()))
                if key > top[:2]:
                    top = (key[0], key[1], (R, xc + dxc, g + R + dlt, on))
    if top[2] is None or top[0] < 0.5:
        return None
    R, cx, cy, on = top[2]
    return R, cx, cy, top[0], P[on]
