# BIRDaero - model check before a run (no bpy): catches the geometry problems that spoil a drag result.
#
# Found on real imported models: a rear door left ~24 cm open by a door animation, tailgate parts floating 0.8 m above
# the roof, models in centimetres or with the wrong forward axis. The check works on world-space vertices of the
# selected meshes, already rotated into tunnel axes (flow, up, across) and scaled to metres.
import numpy as np


def check(parts, length_typed=False, animated=()):
    """parts: list of (object name, (n, 3) vertices in metres, tunnel axes: flow, up, across).
    length_typed: the user typed a Real Length (scale is handled). animated: names of objects whose pose comes from an
    animation. Returns (issues, dims) - issues as (level 'ERROR'|'WARNING'|'INFO', text, [object names])."""
    issues = []
    parts = [(n, np.asarray(p, dtype=np.float64)) for n, p in parts if len(p)]
    if not parts:
        return [('ERROR', "No mesh vertices selected.", [])], None
    P, own = [], []
    total = sum(len(p) for _, p in parts)
    step = max(1, total // 200000)
    for i, (n, p) in enumerate(parts):
        if len(p) > 50 * step:
            p = p[::step]
        P.append(p)
        own.append(np.full(len(p), i))
    P = np.vstack(P)
    own = np.concatenate(own)
    mn, mx = P.min(0), P.max(0)
    L, H, W = (mx - mn)
    dims = (float(L), float(H), float(W))
    # scale and orientation
    if not length_typed and not (2.5 <= L <= 7.5):
        issues.append(('ERROR', "Length along the flow is %.2f m: a car is 3-6 m. Wrong units? Type the Real Length."
                       % L, []))
    if H > L or W > L:
        issues.append(('ERROR', "The model is taller or wider (%.2f / %.2f m) than long (%.2f m): check Nose "
                       "Direction." % (H, W, L), []))
    if 2.5 <= L <= 7.5 and not (0.22 <= H / L <= 0.45):
        issues.append(('WARNING', "Height %.2f m is unusual for a %.2f m long car: floating parts?" % (H, L), []))
    # floating parts: not connected to the main body (gap of more than ~10 cm), e.g. a tailgate part above the roof
    cell = 0.05
    key = np.floor((P - mn) / cell).astype(np.int64)
    shape = key.max(0) + 5
    occ = np.zeros(shape, dtype=bool)
    occ[key[:, 0] + 2, key[:, 1] + 2, key[:, 2] + 2] = True
    grown = occ.copy()
    for ax in range(3):  # close gaps up to ~2 cells
        g = grown
        grown = g | np.roll(g, 1, axis=ax) | np.roll(g, -1, axis=ax)
    grown[0], grown[-1] = False, False  # no wrap-around through the border (np.roll)
    grown[:, 0], grown[:, -1] = False, False
    grown[:, :, 0], grown[:, :, -1] = False, False
    # the main body: flood fill from the most occupied column's middle
    counts = occ.sum(axis=1)
    i0, k0 = np.unravel_index(np.argmax(counts), counts.shape)
    j0 = int(np.flatnonzero(occ[i0, :, k0])[len(np.flatnonzero(occ[i0, :, k0])) // 2])
    main = np.zeros_like(grown)
    main[i0, j0, k0] = True
    for _ in range(4 * int(shape.max())):
        prev = main
        main = main | np.roll(main, 1, 0) | np.roll(main, -1, 0)
        main = main | np.roll(main, 1, 1) | np.roll(main, -1, 1)
        main = main | np.roll(main, 1, 2) | np.roll(main, -1, 2)
        main &= grown
        if main.sum() == prev.sum():
            break
    inside = main[key[:, 0] + 2, key[:, 1] + 2, key[:, 2] + 2]
    # interior parts (seats, dashboard, trim) are not attached either, but they sit inside the body: the main body is
    # above them and on both sides. Those are harmless (the cabin is filled), so they are not reported.
    # (above + both sides only: many imported models have no closed floor under the seats)
    above = np.flip(np.logical_or.accumulate(np.flip(main, 1), axis=1), 1)
    left = np.logical_or.accumulate(main, axis=2)
    right = np.flip(np.logical_or.accumulate(np.flip(main, 2), axis=2), 2)
    enc = above & left & right
    enclosed = enc[key[:, 0] + 2, key[:, 1] + 2, key[:, 2] + 2]
    for i, (n, _) in enumerate(parts):
        sel = own == i
        if sel.any() and inside[sel].mean() < 0.5 and enclosed[sel].mean() < 0.8:
            c = P[sel].mean(0)
            d = c - P.mean(0)
            word = ("above" if d[1] > 0 else "below") if abs(d[1]) > max(abs(d[0]) * 0.3, abs(d[2])) else \
                   (("behind" if d[0] > 0 else "in front of") if abs(d[0]) > abs(d[2]) else "beside")
            issues.append(('ERROR', "'%s' floats %s the body, not attached to it: a part out of place?" % (n, word), [n]))
    # open doors: parts in the middle of the car standing out sideways
    x = P[:, 0]
    x0, x1 = x.min(), x.max()
    zc = 0.5 * (np.percentile(P[:, 2], 0.5) + np.percentile(P[:, 2], 99.5))
    az = np.abs(P[:, 2] - zc)
    mid = (x > x0 + 0.45 * (x1 - x0)) & (x < x0 + 0.85 * (x1 - x0))
    if mid.sum() > 50:
        body = np.percentile(az[mid], 99.5)
        far = mid & (az > body + 0.06)
        if far.sum() >= 5:
            names = sorted({parts[i][0] for i in np.unique(own[far])})
            issues.append(('ERROR', "Parts at the doors stand %.0f cm out of the side: is a door open? (%s)"
                           % ((az[far].max() - body) * 100.0, ", ".join(names[:3]) + (" ..." if len(names) > 3 else "")),
                           names))
    if animated:
        a = sorted(animated)
        issues.append(('WARNING', "%d part(s) are animated (e.g. '%s'): the run uses the pose of the current frame. "
                       "Make sure doors, bonnet and tailgate are closed." % (len(a), a[0]), a))
    if sum(1 for lev, _, _ in issues if lev == 'ERROR' and 'floats' in _) > 6:  # many: summarise
        fl = [o for lev, t, objs in issues if 'floats' in t for o in objs]
        issues = [i for i in issues if 'floats' not in i[1]]
        issues.append(('ERROR', "%d parts float away from the body (e.g. '%s'): parts out of place?" % (len(fl), fl[0]), fl))
    uniq = list(issues)
    order = {'ERROR': 0, 'WARNING': 1, 'INFO': 2}
    uniq.sort(key=lambda t: order[t[0]])
    return uniq, dims
