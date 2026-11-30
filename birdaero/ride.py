# BIRDaero - ride check (no bpy): do all four tyres touch the ground the same way?
#
# Imported car models often sit slightly nose-up or nose-down (or leaning to one side): then only one axle touches the
# road in the tunnel and the other wheels hover above it, which changes the underbody flow. The check finds the tyres
# from the mesh alone (a circle through the tread, standing on its lowest point - a circle stays a circle when the car
# is tilted), fits a plane through the four contact points and reports how far it is from level.
import math

import numpy as np

from . import wheels as _wheels

LEVEL_MM = 2.0   # up to this the car counts as level
WARN_MM = 5.0    # from this on the model check warns


def _tyre_in(pts, xa, xb, side, zmid, half_w, tries=5):
    """Lowest tyre in one quadrant: pts (n, 3) metres (x along the flow, nose at min x; y up; z across)."""
    lat = (pts[:, 2] - zmid) * side
    q = pts[(pts[:, 0] >= xa) & (pts[:, 0] <= xb) & (lat > 0.30 * half_w)]
    if len(q) < 12:
        return None
    y0 = q[:, 1].min()
    q = q[q[:, 1] < y0 + 1.2]
    cand = q[np.argsort(q[:, 1])]
    banned = np.zeros(len(cand), bool)
    for _ in range(tries):
        free = np.flatnonzero(~banned)
        if not len(free):
            return None
        p = cand[free[0]]
        g = p[1]
        patch = cand[(np.abs(cand[:, 0] - p[0]) < 0.25) & (cand[:, 1] < g + 0.02)
                     & (np.abs(cand[:, 2] - p[2]) < 0.35)]
        xc = 0.5 * (patch[:, 0].min() + patch[:, 0].max())
        za, zb = patch[:, 2].min(), patch[:, 2].max()
        P = q[(q[:, 2] > za - 0.08) & (q[:, 2] < zb + 0.08) & (np.abs(q[:, 0] - xc) < 0.62)]
        if len(P) > 30000:  # dense tyre meshes: a thinned tread is still a circle (keeps the check to seconds)
            P = P[::int(math.ceil(len(P) / 30000.0))]
        fit = _wheels._fit_tread(P, xc, g)
        if fit is not None:
            r, cx, cy, cover, on = fit
            bottom = P[(np.abs(P[:, 0] - cx) < 0.25 * r)]
            gy = float(bottom[:, 1].min()) if len(bottom) else float(g)
            return dict(x=float(cx), y=gy, z=float(0.5 * (on[:, 2].min() + on[:, 2].max())), r=float(r),
                        cover=float(cover))
        banned |= np.abs(cand[:, 0] - p[0]) < 0.3  # a body lip or skirt, not a tyre: look further
    return None


def check(T):
    """T: triangles (n, 3, 3) or points (n, 3) in metres, model axes (x along the flow with the nose at min x, y up,
    z across). Returns a dict: wheels (list of x, y, z, r, axle 'F'/'R', side 'L'/'R'), front_mm (front contact
    height minus rear), side_mm (left minus right), pitch_deg (+ = nose up), roll_deg, normal (unit plane normal, model
    axes), pivot (centroid of the contacts), level (bool), found (number of tyres)."""
    T = np.asarray(T, dtype=np.float64)
    if T.ndim == 3:
        pts = np.concatenate([T.reshape(-1, 3), ((T + np.roll(T, 1, axis=1)) / 2.0).reshape(-1, 3)])
    else:
        pts = T.reshape(-1, 3)
    pts = np.unique(np.round(pts, 4), axis=0)
    mn, mx = pts.min(0), pts.max(0)
    L = mx[0] - mn[0]
    zmid, half_w = 0.5 * (mn[2] + mx[2]), 0.5 * (mx[2] - mn[2])
    pts = pts[pts[:, 1] < mn[1] + 1.3]  # the lower part is enough
    found = []
    for axle, (a, b) in (('F', (0.04, 0.46)), ('R', (0.54, 0.98))):
        for side, s in (('L', 1.0), ('R', -1.0)):  # tunnel z = flow x up: +z is the car's left
            w = _tyre_in(pts, mn[0] + a * L, mn[0] + b * L, s, zmid, half_w)
            if w is not None:
                w.update(axle=axle, side=side)
                found.append(w)
    res = dict(wheels=found, found=len(found), front_mm=None, side_mm=None, pitch_deg=None, roll_deg=None,
               normal=None, pivot=None, level=None)
    fr = [w for w in found if w['axle'] == 'F']
    re = [w for w in found if w['axle'] == 'R']
    if not fr or not re:
        return res
    xf, yf = np.mean([w['x'] for w in fr]), np.mean([w['y'] for w in fr])
    xr, yr = np.mean([w['x'] for w in re]), np.mean([w['y'] for w in re])
    wb = xr - xf
    res['front_mm'] = 1000.0 * (yf - yr)
    res['pitch_deg'] = math.degrees(math.atan2(yf - yr, wb))  # nose at min x: front higher = nose up
    C = np.array([[w['x'], w['y'], w['z']] for w in found])
    side_mm, roll = 0.0, 0.0
    lt = [w for w in found if w['side'] == 'L']
    rt = [w for w in found if w['side'] == 'R']
    if lt and rt and len(found) >= 3:
        # plane y = a + bx x + bz z through the contacts; with 3 points it is exact, with 4 a least-squares fit
        A = np.column_stack([np.ones(len(C)), C[:, 0], C[:, 2]])
        a, bx, bz = np.linalg.lstsq(A, C[:, 1], rcond=None)[0]
        track = np.mean([w['z'] for w in lt]) - np.mean([w['z'] for w in rt])
        side_mm = 1000.0 * bz * track  # left minus right
        roll = math.degrees(math.atan(bz))  # + = left side up
    else:
        bx, bz = (yr - yf) / wb, 0.0
    n = np.array([-bx, 1.0, -bz])
    res.update(side_mm=float(side_mm), roll_deg=float(roll), normal=(n / np.linalg.norm(n)).tolist(),
               pivot=C.mean(0).tolist(), wheelbase=float(wb))
    res['level'] = bool(abs(res['front_mm']) <= LEVEL_MM and abs(side_mm) <= LEVEL_MM)
    return res


def describe(res):
    """(level 'ERROR'|'WARNING'|'INFO'|None, one-line text) for the model check."""
    if res is None or res.get('front_mm') is None:
        n = 0 if res is None else res.get('found', 0)
        return 'INFO', "Ride check: found %d of 4 tyres, so the stance could not be checked." % n
    f, s = res['front_mm'], res['side_mm'] or 0.0
    if res['level']:
        return None, "Ride: level (front/rear %+.0f mm, left/right %+.0f mm)." % (f, s)
    parts = []
    if abs(f) > LEVEL_MM:
        parts.append("front wheels %.0f mm %s the rear (nose %s %.2f°)" % (abs(f), "above" if f > 0 else "below",
                                                                            "up" if f > 0 else "down",
                                                                            abs(res['pitch_deg'])))
    if abs(s) > LEVEL_MM:
        parts.append("left wheels %.0f mm %s the right" % (abs(s), "above" if s > 0 else "below"))
    lvl = 'WARNING' if max(abs(f), abs(s)) >= WARN_MM else 'INFO'
    return lvl, "Ride: " + "; ".join(parts) + ". Level Car sets all four on the ground."
