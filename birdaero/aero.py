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
# Literature shares of the drag of a closed passenger car, % (Hucho; Wolf-Heinrich). Kept for reference only: since v0.9.5
# an area is compared with the other cars run at the same quality (see fleet_baseline), because the shares that BIRDaero
# measures depend on the solver mode (Fine: front 45 %, Zoom: front 56 %) and do not match the literature values.
TYPICAL = {'FRONT': 15.0, 'UPPER': 12.0, 'MIRRORS': 4.0, 'WHEELS': 27.0, 'UNDER': 14.0, 'REAR': 28.0}

# Shipped reference: median and robust spread (1.48 x MAD) of the zone shares, % - the 13 cars of the 4 Dec 2026 library at
# Zoom and the 5 cars at Fine (the spread is never below MIN_SPREAD), all v0.9.4 runs on the 4070. Used until the user's own library has MIN_FLEET other cars.
FLEET_DEFAULT = {
    'ZOOM': dict(n=13, median=dict(FRONT=55.6, UPPER=17.3, MIRRORS=1.5, WHEELS=10.5, UNDER=0.0, REAR=19.2),
                 spread=dict(FRONT=3.0, UPPER=1.6, MIRRORS=1.5, WHEELS=6.1, UNDER=3.7, REAR=5.5)),
    'FINE': dict(n=5, median=dict(FRONT=45.2, UPPER=13.7, MIRRORS=2.0, WHEELS=3.4, UNDER=7.6, REAR=27.7),
                 spread=dict(FRONT=1.5, UPPER=1.5, MIRRORS=1.5, WHEELS=2.8, UNDER=3.6, REAR=1.5)),
}
MIN_FLEET = 4          # other cars at the same quality needed to use the user's own library
MIN_SPREAD = 1.5       # points; a zone spread below this is treated as this
OUTLIER_K = 2.0        # an area stands out when it is this many spreads above the median ...
OUTLIER_MIN = 2.0      # ... and at least this many points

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
    if not 2.0 < L * dx < 9.0:  # a wrong Real Length (e.g. 1.3 m) would make every area collapse into one: assume 4.8 m
        m = L / 4.8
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


def valid_shares(zones):
    """Zone shares (%) of one run as a dict, or None when the analysis is unusable (all drag in one area, no front
    end: a wrong scale or a broken solid)."""
    try:
        sh = {k: float(zones[k]['share'] if isinstance(zones[k], dict) else zones[k]) for k in ZONES}
    except (KeyError, TypeError, ValueError):
        return None
    if max(sh.values()) >= 90.0 or sh['FRONT'] < 5.0 or abs(sum(sh.values()) - 100.0) > 1.0:
        return None
    return sh


def _median_spread(rows):
    med, spr = {}, {}
    for k in ZONES:
        v = np.array([r[k] for r in rows], dtype=np.float64)
        m = float(np.median(v))
        med[k] = m
        spr[k] = max(MIN_SPREAD, 1.4826 * float(np.median(np.abs(v - m))))
    return med, spr


def fleet_baseline(records, quality, exclude_case=None):
    """Reference shares for the cars run at this quality. records: dicts with case, quality, engine, time, zones (share
    per area). One run per car (the latest valid one); the car being looked at is left out. Uses the user's own library
    when it holds MIN_FLEET other cars, otherwise the shipped FLEET_DEFAULT. Returns dict(n, median, spread, source)
    or None when there is nothing to compare with at this quality."""
    last = {}
    for r in sorted(records, key=lambda r: r.get('time', '')):
        if r.get('quality') != quality or r.get('engine', 'FLUIDX3D') != 'FLUIDX3D' or r.get('case') == exclude_case:
            continue
        sh = valid_shares(r.get('zones') or {})
        if sh:
            last[r.get('case')] = sh
    if len(last) >= MIN_FLEET:
        med, spr = _median_spread(list(last.values()))
        return dict(n=len(last), median=med, spread=spr, source='library')
    d = FLEET_DEFAULT.get(quality)
    if d:
        return dict(n=d['n'], median=dict(d['median']), spread=dict(d['spread']), source='shipped')
    return None


def outliers(an_zones, base):
    """Areas clearly above the reference cars: {zone: excess in points}. Only the high side counts (a low share is
    not a problem)."""
    out = {}
    if not base:
        return out
    for k in ZONES:
        z = an_zones.get(k)
        if not z:
            continue
        ex = z['share'] - base['median'][k]
        if ex >= max(OUTLIER_K * base['spread'][k], OUTLIER_MIN):
            out[k] = ex
    return out


def spot_place(spot, geom, dx):
    """Where a hot spot is, in words: 'centre, 0.42 m above the road, 0.3 m behind the nose'."""
    try:
        x, y, z = spot['pos']
        L = geom['L'] * dx
        if not 2.0 < L < 9.0:
            return "%d%% along the car" % round(100.0 * (x - geom['xmin']) / geom['L'])
        along = (x - geom['xmin']) * dx
        height = max(0.0, (y - geom['ymin']) * dx)
        side = (z - geom['zc']) * dx
        pos = "centre" if abs(side) < 0.2 else "%.1f m off-centre" % abs(side)
        where = ("%.1f m behind the nose" % along) if along < 0.5 * L else ("%.1f m before the tail" % (L - along))
        return "%s, %.2f m above the road, %s" % (pos, height, where)
    except (KeyError, TypeError, ValueError):
        return ""


def suggestions(an, electric=True, limit=4, base=None, cd=None):
    """Design hints per area. an: dict with zones (and spots, geom, dx when known); base: fleet_baseline().
    cd: calibrated Cd, to size an area in counts (1 count = 0.001 Cd).

    With a baseline, the areas that stand out against the reference cars come first (kind 'outlier', biggest excess
    first). When none stands out, the zones of the largest hot spots follow (kind 'hotspot'): lower confidence, since the
    front stagnation and the wake always cost drag. Without a baseline the list is empty.
    Returns a list of dicts: zone, label, kind, share, ref (median share of the other cars or None), counts, where, hints."""
    zones = an.get('zones', {})
    spots = an.get('spots') or []
    geom, dx = an.get('geom') or {}, an.get('dx') or 0.0
    res = []
    if base:
        out = outliers(zones, base)
        for k, ex in sorted(out.items(), key=lambda t: -t[1])[:limit]:
            label, hints = SUGGEST[k]
            top = next((s for s in spots if s.get('zone') == k), None)
            res.append(dict(zone=k, label=label, kind='outlier', share=zones[k]['share'], ref=base['median'][k],
                            counts=(ex / 100.0 * cd * 1000.0) if cd else None,
                            where=spot_place(top, geom, dx) if top else '', hints=list(hints)))
        if not res:
            seen = set()
            for s in spots:
                k = s.get('zone')
                if k in seen or k not in SUGGEST or len(res) >= min(limit, 2):
                    continue
                seen.add(k)
                label, hints = SUGGEST[k]
                res.append(dict(zone=k, label=label, kind='hotspot', share=zones.get(k, {}).get('share', 0.0),
                                ref=base['median'][k], counts=(s['share'] / 100.0 * cd * 1000.0) if cd else None,
                                where=spot_place(s, geom, dx), hints=list(hints), spot_share=s['share']))
    if not electric:
        res.append(dict(zone='COOLING', label="Cooling (combustion car)", kind='note', share=0.0, ref=None, counts=None,
                        where='', hints=["The model has a closed front, so cooling drag is only estimated (Combustion "
                                         "type). Grille shutters and ducted radiators that send the air out through "
                                         "the wheel arches or the bonnet save the most."]))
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
