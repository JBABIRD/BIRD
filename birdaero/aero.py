# BIRDaero - aero analysis of a finished FluidX3D run (no bpy): where the drag comes from, hot spots and suggestions.
#
# Input is the time-averaged force on every surface cell of the body (surface_force.bin, v0.8.0 setup) in tunnel axes
# [flow, up, across]. Everything here works on those cells:
#   * drag build-up curve  - cumulative drag from the nose to the tail
#   * drag by area         - front end, upper body & sides, mirrors, wheels & arches, underbody, rear end
#   * hot spots            - the few places that cost the most drag
#   * suggestions          - design hints for the areas above their typical share
# The areas are found from the shape alone (no part names needed), so they are approximate: good enough to point a
# designer at a region, not a substitute for a proper part-by-part breakdown.
import numpy as np

ZONES = ('FRONT', 'UPPER', 'MIRRORS', 'WHEELS', 'UNDER', 'REAR')
ZONE_LABEL = {'FRONT': "Front end", 'UPPER': "Upper body & sides", 'MIRRORS': "Mirrors",
              'WHEELS': "Wheels & arches", 'UNDER': "Underbody", 'REAR': "Rear end"}
# Typical share of the total drag on a closed (no cooling flow) passenger-car model, % - literature values for
# passenger cars (Hucho; Wolf-Heinrich), refined with BIRDaero runs as they come in. Used only to say "above typical".
TYPICAL = {'FRONT': 15.0, 'UPPER': 12.0, 'MIRRORS': 4.0, 'WHEELS': 27.0, 'UNDER': 14.0, 'REAR': 28.0}

SUGGEST = {
    'FRONT': ("Front end", [
        "Round the bumper corners (radius of 50 mm or more) so the air turns around the sides without separating.",
        "Add air curtains: slots in the bumper corners that blow a sheet of air along the front wheels.",
        "Keep the lower grille opening small, or plan active shutters."]),
    'UPPER': ("Upper body", [
        "Soften the A-pillar and windscreen-to-roof radii; avoid steps between screen, pillar and side glass.",
        "Check roof rails, antennas and gaps: they add drag on the roof."]),
    'MIRRORS': ("Mirrors", [
        "Use a slimmer mirror housing and stalk, place it further from the side glass, or use cameras."]),
    'WHEELS': ("Wheels & arches", [
        "Use flatter wheel faces (aero covers) and less tyre sidewall standing out of the body.",
        "Add small spats ahead of the front tyres and air curtains to guide the flow past the wheels.",
        "Close the wheel arches towards the inside and keep the gap around the tyre small."]),
    'UNDER': ("Underbody", [
        "Cover the underbody smoothly from the front bumper to the rear axle.",
        "Add a rear diffuser (rising floor behind the rear axle) and close gaps around the axles."]),
    'REAR': ("Rear end", [
        "Taper the rear in plan and side view (boat-tailing, about 5-10 degrees) to make the wake smaller.",
        "Extend the roof spoiler and give tail lights and bumper sharp outer edges, so the flow leaves cleanly.",
        "Reduce the flat base area at the rear; a small rear diffuser also raises the base pressure."]),
}


def _zone_masks(pos, dx):
    """Boolean masks per zone for surface cells at pos (tunnel cells: flow, up, across); dx = metres per cell."""
    x, y, z = pos[:, 0], pos[:, 1], pos[:, 2]
    xmin, xmax = np.percentile(x, 0.05), np.percentile(x, 99.95)
    ymin, ymax = np.percentile(y, 0.05), np.percentile(y, 99.95)
    L = max(xmax - xmin, 1.0)
    Hb = max(ymax - ymin, 1.0)
    zc = 0.5 * (np.percentile(z, 0.5) + np.percentile(z, 99.5))
    az = np.abs(z - zc)
    m = 1.0 / dx  # cells per metre
    mid = (x > xmin + 0.45 * L) & (x < xmin + 0.85 * L)
    hw = np.percentile(az[mid], 99.0) if mid.any() else np.percentile(az, 99.0)  # body half-width without mirrors
    # axles: where the tyres touch the road (lowest cells), split into front and rear
    low = y <= ymin + max(1.5, 0.03 * m)
    if low.sum() < 8:
        low = y <= np.percentile(y, 2.0)
    xl = x[low]
    xmid = xmin + 0.5 * L
    axles = [float(np.median(xl[xl < xmid])) if (xl < xmid).any() else xmin + 0.18 * L,
             float(np.median(xl[xl >= xmid])) if (xl >= xmid).any() else xmin + 0.80 * L]
    wheel = np.zeros(len(x), dtype=bool)
    for xa in axles:
        wheel |= (np.abs(x - xa) < 0.50 * m) & (y < ymin + 0.80 * m) & (az > hw - 0.35 * m)
    mirrors = (~wheel & (x > xmin + 0.15 * L) & (x < xmin + 0.50 * L) & (y > ymin + 0.45 * Hb)
               & (az > hw + 0.03 * m))
    under = ~wheel & ~mirrors & (y < ymin + 0.22 * m) & (az < hw - 0.10 * m)
    rest = ~(wheel | mirrors | under)
    front = rest & (x < xmin + 0.15 * L)
    rear = rest & (x > xmax - 0.15 * L)
    upper = rest & ~front & ~rear
    geom = dict(xmin=float(xmin), xmax=float(xmax), ymin=float(ymin), ymax=float(ymax), zc=float(zc), hw=float(hw),
                L=float(L), axles=axles)
    return dict(FRONT=front, UPPER=upper, MIRRORS=mirrors, WHEELS=wheel, UNDER=under, REAR=rear), geom


def analyse(pos, F, frontal_cells, u0, dx, cal=1.0, n_curve=160, n_spots=5):
    """Drag analysis of one run.

    pos, F        : surface cells (tunnel cells) and their time-averaged force (lattice units, drag = +flow)
    frontal_cells : reference area in cells (the same one Cd is based on); u0: lattice inflow speed
    dx            : metres per cell; cal: calibration factor (raw Cd -> calibrated), applied to absolute numbers
    Returns a dict that pickles and turns into JSON easily."""
    pos = np.asarray(pos, dtype=np.float64)
    F = np.asarray(F, dtype=np.float64)
    q = 0.5 * u0 * u0 * max(1.0, float(frontal_cells))
    cd_i = F[:, 0] / q                       # raw Cd contribution of every surface cell
    total = float(cd_i.sum())
    masks, geom = _zone_masks(pos, dx)
    zones = {}
    for k in ZONES:
        v = float(cd_i[masks[k]].sum())
        zones[k] = dict(cd=v * cal, share=100.0 * v / total if total else 0.0)
    # build-up curve from the nose (x = 0 m) to the tail
    x = pos[:, 0]
    x0, x1 = geom['xmin'], geom['xmax']
    edges = np.linspace(x0 - 0.5, x1 + 0.5, n_curve + 1)
    per = np.histogram(x, bins=edges, weights=cd_i)[0]
    curve_x = ((edges[1:] - x0) * dx).tolist()
    curve = (np.cumsum(per) * cal).tolist()
    # hot spots: positive drag summed in ~12 cm bins, neighbourhood sums, peaks at least 0.45 m apart
    b = max(1, int(round(0.12 / dx)))
    key = np.floor(pos / b).astype(np.int64)
    kmin = key.min(0)
    key -= kmin
    shape = key.max(0) + 1
    grid = np.zeros(shape, dtype=np.float64)
    np.add.at(grid, (key[:, 0], key[:, 1], key[:, 2]), np.clip(cd_i, 0.0, None))
    sm = grid.copy()
    for ax in range(3):  # 3x3x3 box sum
        a = sm
        sm = a + np.roll(a, 1, axis=ax) + np.roll(a, -1, axis=ax)
    spots = []
    order = np.argsort(sm.ravel())[::-1]
    pos_total = float(np.clip(cd_i, 0.0, None).sum()) or 1.0
    min_sep = 0.45 / (b * dx)
    for idx in order[:4000]:
        c = np.array(np.unravel_index(idx, shape), dtype=np.float64)
        if any(np.linalg.norm(c - s['c']) < min_sep for s in spots):
            continue
        val = float(sm.ravel()[idx])
        if val <= 0:
            break
        centre = (c + kmin + 0.5) * b
        near = np.linalg.norm(pos - centre, axis=1) < 1.5 * b
        zone = max(ZONES, key=lambda k: int((masks[k] & near).sum())) if near.any() else 'UPPER'
        spots.append(dict(c=c, pos=centre.tolist(), share=100.0 * val / pos_total, zone=zone))
        if len(spots) >= n_spots:
            break
    for s in spots:
        del s['c']
    spots = [s for s in spots if s['share'] >= 2.0]
    return dict(version=1, total_raw=total, cal=float(cal), dx=float(dx), zones=zones, curve_x=curve_x, curve=curve, spots=spots,
                geom=geom, cells=int(len(pos)))


def suggestions(an, electric=True, limit=4):
    """Design hints for the areas whose share of the drag is clearly above typical, biggest excess first.
    Returns a list of (area label, share %, typical %, [hints])."""
    out = []
    for k in ZONES:
        z = an['zones'].get(k)
        if not z:
            continue
        share, typ = z['share'], TYPICAL[k]
        excess = share - typ
        if share >= 1.25 * typ and excess >= 3.0:
            label, hints = SUGGEST[k]
            out.append((excess, label, share, typ, hints))
    out.sort(key=lambda t: -t[0])
    res = [(label, share, typ, hints) for _, label, share, typ, hints in out[:limit]]
    if not electric:
        res.append(("Cooling (combustion car)", 0.0, 0.0,
                    ["The model has a closed front, so cooling drag is only estimated (Combustion type). Grille "
                     "shutters and ducted radiators that send the air out through the wheel arches or the bonnet "
                     "save the most."]))
    return res


def compare(a, b):
    """Differences B - A per area (calibrated Cd) and along the car, for two runs on the same locked grid."""
    out = dict(zones={k: b['zones'][k]['cd'] - a['zones'][k]['cd'] for k in ZONES if k in a['zones'] and k in b['zones']})
    xs = np.linspace(0.0, max(a['curve_x'][-1], b['curve_x'][-1]), 120)
    ca = np.interp(xs, a['curve_x'], a['curve'], right=a['curve'][-1])
    cb = np.interp(xs, b['curve_x'], b['curve'], right=b['curve'][-1])
    out['curve_x'] = xs.tolist()
    out['delta'] = (cb - ca).tolist()
    return out


def energy(cd, area_m2, speed_kmh=130.0, rho=1.2):
    """Aerodynamic drag force (N), power (kW) and energy per 100 km (kWh) at a constant speed."""
    v = speed_kmh / 3.6
    f = 0.5 * rho * v * v * cd * area_m2
    return f, f * v / 1000.0, f * 100000.0 / 3.6e6
