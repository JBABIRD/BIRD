# SPDX-License-Identifier: MIT
# NumPy port of the Slipstream D3Q19 lattice Boltzmann wind tunnel
# (original WebGPU solver: https://github.com/cekuhnen/Slipstream, (c) 2026 Claas Kuhnen, MIT).
#
# Physics kept from the original:
#   * D3Q19 lattice, regularized collision (non-equilibrium part rebuilt from the stress tensor)
#   * light Smagorinsky turbulence model (Cs = 0.1)
#   * Bouzidi curved-wall bounce-back with the wall position measured from the mesh triangles
#   * velocity inlet, pressure outlet, viscous "calm-down" sponge before the outlet
#   * free-slip side walls / ceiling, optional moving road floor
#   * drag / lift / side force by momentum exchange on the wall links
# This module has no Blender dependency so it can be tested on its own.

import numpy as np

EX = np.array([0, 1, -1, 0, 0, 0, 0, 1, -1, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0])
EY = np.array([0, 0, 0, 1, -1, 0, 0, 1, -1, 0, 0, 1, -1, -1, 1, 0, 0, 1, -1])
EZ = np.array([0, 0, 0, 0, 0, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0, -1, 1, -1, 1])
WT = np.array([1 / 3] + [1 / 18] * 6 + [1 / 36] * 12)


def _find(x, y, z):
    for j in range(19):
        if EX[j] == x and EY[j] == y and EZ[j] == z:
            return j
    raise ValueError


OPP = np.array([_find(-EX[i], -EY[i], -EZ[i]) for i in range(19)])
MY = np.array([_find(EX[i], -EY[i], EZ[i]) for i in range(19)])
MZ = np.array([_find(EX[i], EY[i], -EZ[i]) for i in range(19)])

U0 = 0.08  # lattice inflow speed
NU_AIR = 1.5e-5
RHO_AIR = 1.225

# (W, H, D): W along the flow, H up, D across
RESOLUTIONS = {
    'DRAFT': (80, 40, 40),
    'LOW': (96, 48, 48),
    'MEDIUM': (128, 64, 64),
    'HIGH': (176, 88, 88),
    'ULTRA': (240, 120, 120),
}

# moments: [rho, jx, jy, jz, Mxx, Myy, Mzz, Mxy, Mxz, Myz]
_E10 = np.stack([np.ones(19), EX, EY, EZ, EX * EX, EY * EY, EZ * EZ, EX * EY, EX * EZ, EY * EZ]).astype(np.float32)
# populations from [rho, jx, jy, jz, Sxx, Syy, Szz, Sxy, Sxz, Syz] where S = rho*u*u + (1-omega)*Pi_neq
# f_i = w_i [rho + 3 e.j + 4.5 (e_a e_b - delta/3) S_ab]  == equilibrium + regularized non-equilibrium part
_B = (WT[:, None] * np.stack([
    np.ones(19), 3 * EX, 3 * EY, 3 * EZ,
    4.5 * (EX * EX - 1 / 3), 4.5 * (EY * EY - 1 / 3), 4.5 * (EZ * EZ - 1 / 3),
    9.0 * EX * EY, 9.0 * EX * EZ, 9.0 * EY * EZ], axis=1)).astype(np.float32)


# direction groups for the BLAS-free moment / reconstruction code
_AX = {a: (np.flatnonzero(E == 1), np.flatnonzero(E == -1)) for a, E in (('x', EX), ('y', EY), ('z', EZ))}
_PAIRS = {}
for _a, _b, _Ea, _Eb in (('x', 'y', EX, EY), ('x', 'z', EX, EZ), ('y', 'z', EY, EZ)):
    _PAIRS[_a + _b] = {(sa, sb): int(np.flatnonzero((_Ea == sa) & (_Eb == sb))[0]) for sa in (1, -1) for sb in (1, -1)}
_AXIS_DIR = {(a, s): int(np.flatnonzero((E == s) & (np.abs(EX) + np.abs(EY) + np.abs(EZ) == 1))[0])
             for a, E in (('x', EX), ('y', EY), ('z', EZ)) for s in (1, -1)}


def moments(G, M):
    """M[0:10] = [rho, jx, jy, jz, Mxx, Myy, Mzz, Mxy, Mxz, Myz] of populations G (19, N).
    Written as grouped sums instead of a matrix product: Blender's bundled NumPy has no fast BLAS."""
    np.sum(G, axis=0, out=M[0])
    for k, a in enumerate('xyz'):
        pos, neg = _AX[a]
        P = G[pos[0]] + G[pos[1]]
        for i in pos[2:]:
            P += G[i]
        Nn = G[neg[0]] + G[neg[1]]
        for i in neg[2:]:
            Nn += G[i]
        np.subtract(P, Nn, out=M[1 + k])
        np.add(P, Nn, out=M[4 + k])
    for k, ab in enumerate(('xy', 'xz', 'yz')):
        d = _PAIRS[ab]
        np.add(G[d[(1, 1)]], G[d[(-1, -1)]], out=M[7 + k])
        M[7 + k] -= G[d[(1, -1)]]
        M[7 + k] -= G[d[(-1, 1)]]


def reconstruct(F, rho, j, S):
    """F[i] = w_i [rho + 3 e.j + 4.5 (e_a e_b - delta/3) S_ab] for all 19 directions.
    j = (jx, jy, jz); S = (Sxx, Syy, Szz, Sxy, Sxz, Syz)."""
    sxx, syy, szz, sxy, sxz, syz = S
    base = rho - 1.5 * (sxx + syy + szz)
    np.multiply(base, np.float32(WT[0]), out=F[0])
    diag = {'x': 4.5 * sxx, 'y': 4.5 * syy, 'z': 4.5 * szz}
    j3 = {'x': 3.0 * j[0], 'y': 3.0 * j[1], 'z': 3.0 * j[2]}
    w1, w2 = np.float32(WT[1]), np.float32(WT[7])
    for a in 'xyz':
        P = base + diag[a]
        np.multiply(P + j3[a], w1, out=F[_AXIS_DIR[(a, 1)]])
        np.multiply(P - j3[a], w1, out=F[_AXIS_DIR[(a, -1)]])
    for ab, sab in (('xy', sxy), ('xz', sxz), ('yz', syz)):
        a, b = ab
        Q = base + diag[a] + diag[b]
        c = 9.0 * sab
        U = Q + c
        V = Q - c
        s = j3[a] + j3[b]
        t = j3[a] - j3[b]
        d = _PAIRS[ab]
        np.multiply(U + s, w2, out=F[d[(1, 1)]])
        np.multiply(U - s, w2, out=F[d[(-1, -1)]])
        np.multiply(V + t, w2, out=F[d[(1, -1)]])
        np.multiply(V - t, w2, out=F[d[(-1, 1)]])


def feq_vec(rho, u):
    """Equilibrium for one velocity (u: 3-vector); returns (19,) array."""
    u = np.asarray(u, dtype=np.float64)
    eu = 3.0 * (EX * u[0] + EY * u[1] + EZ * u[2])
    return WT * rho * (1.0 + eu + 0.5 * eu * eu - 1.5 * float(u @ u))


def _shift_slices(e, n):
    """dst/src slices for streaming one step along an axis of length n with lattice offset e."""
    if e > 0:
        return slice(e, n), slice(0, n - e)
    if e < 0:
        return slice(0, n + e), slice(-e, n)
    return slice(0, n), slice(0, n)


def scaled_reynolds(speed_kmh):
    """The 'resolved' surface-layer mode of Slipstream: Re rises with speed but stays resolvable on the grid."""
    return 400.0 + (speed_kmh - 10.0) / 190.0 * 6000.0


class Tunnel:
    """A running lattice Boltzmann wind tunnel around a voxelized body.

    solid  : (D, H, W) bool array
    links  : dict with 'c' (flat fluid cell), 'o' (direction fluid->solid), 'q' (wall fraction, <0 = unknown)
    frontal: frontal area in cells (projected onto the y-z plane)
    """

    def __init__(self, W, H, D, solid, links, frontal, ref_len_cells, reynolds, ground=False, u0=U0):
        self.W, self.H, self.D = W, H, D
        self.N = W * H * D
        self.u0 = float(u0)
        self.ground = bool(ground)
        self.solid = solid.astype(bool)
        self.solid_idx = np.flatnonzero(self.solid.ravel())
        self.frontal = max(1, int(frontal))
        self.ref_len = float(ref_len_cells)
        self.reynolds_target = float(reynolds)
        self.damp = 1.0
        self._build_links(links)
        self._alloc()
        self.set_viscosity()
        self.reset()

    # ---------------------------------------------------------------- setup
    def _build_links(self, links):
        W, H, D = self.W, self.H, self.D
        c_all = np.asarray(links['c'], dtype=np.int64)
        o_all = np.asarray(links['o'], dtype=np.int64)
        q_all = np.asarray(links['q'], dtype=np.float32)
        solid_flat = self.solid.ravel()
        self.links = []
        for i in range(1, 19):
            o = OPP[i]
            sel = o_all == o
            c = c_all[sel]
            q = q_all[sel]
            if c.size == 0:
                self.links.append(None)
                continue
            x = c % W
            y = (c // W) % H
            z = c // (W * H)
            # neighbour one step further from the wall (used when the wall is closer than half a link)
            nx, ny, nz = x + EX[i], y + EY[i], z + EZ[i]
            inside = (nx >= 0) & (nx < W) & (ny >= 0) & (ny < H) & (nz >= 0) & (nz < D)
            n = np.where(inside, nx + W * (ny + H * nz), 0)
            n_ok = inside & ~solid_flat[n]
            lo = (q >= 0) & (q < 0.5) & n_ok
            hi = q >= 0.5
            self.links.append({
                'i': i, 'o': o, 'c': c,
                'lo': np.flatnonzero(lo), 'q_lo': q[lo], 'n_lo': n[lo],
                'hi': np.flatnonzero(hi), 'q_hi': q[hi],
            })
        self.n_links = int(c_all.size)

    def _alloc(self):
        W, H, D = self.W, self.H, self.D
        self.f = np.empty((19, D, H, W), dtype=np.float32)
        self.g = np.empty_like(self.f)
        self.moments = np.empty((10, self.N), dtype=np.float32)
        self.mprime = np.empty((10, self.N), dtype=np.float32)
        self.rho = np.ones(self.N, dtype=np.float32)
        self.u = np.zeros((3, self.N), dtype=np.float32)
        self.feq_in = feq_vec(1.0, (self.u0, 0, 0)).astype(np.float32)
        self.avg = None
        self.avg_n = 0

    def set_viscosity(self):
        nu = max(1e-4, self.u0 * self.ref_len / (self.reynolds_target / self.damp))
        self.nu = nu
        self.tau = 0.5 + 3.0 * nu
        self.sim_re = self.u0 * self.ref_len / nu
        # calm-down zone before the exit: extra viscosity so wake swirls do not reflect off the outlet
        x = np.arange(self.W, dtype=np.float32)
        sp0 = self.W * 0.8
        qx = np.clip((x - sp0) / (self.W - sp0), 0, None)
        tau_x = self.tau + 0.4 * qx * qx
        self.tau_cells = np.broadcast_to(tau_x, (self.D, self.H, self.W)).ravel().astype(np.float32)
        self.tau_sq = self.tau_cells * self.tau_cells

    def reset(self):
        self.f[:] = self.feq_in[:, None, None, None]
        self.f.reshape(19, -1)[:, self.solid_idx] = WT[:, None]
        self.steps = 0
        self.avg = None
        self.avg_n = 0
        self.last_force = np.zeros(3)

    # ---------------------------------------------------------------- one time step
    def step(self, measure=True, keep_fields=False):
        f, g = self.f, self.g
        W, H, D = self.W, self.H, self.D

        # 1) streaming (pull): g[i](x) = f[i](x - e_i)
        for i in range(19):
            dz, sz = _shift_slices(EZ[i], D)
            dy, sy = _shift_slices(EY[i], H)
            dx, sx = _shift_slices(EX[i], W)
            g[i, dz, dy, dx] = f[i, sz, sy, sx]

        # 2) boundaries (later rules win, same priority as the original kernel)
        for i in range(19):
            if EZ[i] == 1:
                g[i, 0] = f[MZ[i], 0]
            elif EZ[i] == -1:
                g[i, D - 1] = f[MZ[i], D - 1]
        for i in range(19):
            if EY[i] == -1:  # ceiling: free slip
                g[i, :, H - 1] = f[MY[i], :, H - 1]
        for i in range(19):
            if EY[i] == 1:  # floor
                if self.ground:  # moving road: bounce-back from a wall moving at the wind speed
                    g[i, :, 0] = f[OPP[i], :, 0] + 6.0 * WT[i] * EX[i] * self.u0
                else:
                    g[i, :, 0] = f[MY[i], :, 0]
        # pressure outlet: density 1 with the exit cell's own velocity
        fo = f[:, :, :, W - 1]
        r_o = fo.sum(axis=0)
        uox = np.tensordot(EX.astype(np.float32), fo, axes=1) / r_o
        uoy = np.tensordot(EY.astype(np.float32), fo, axes=1) / r_o
        uoz = np.tensordot(EZ.astype(np.float32), fo, axes=1) / r_o
        usq = 1.5 * (uox * uox + uoy * uoy + uoz * uoz)
        for i in range(19):
            if EX[i] == -1:
                eu = 3.0 * (EX[i] * uox + EY[i] * uoy + EZ[i] * uoz)
                g[i, :, :, W - 1] = WT[i] * (1.0 + eu + 0.5 * eu * eu - usq)
        for i in range(19):
            if EX[i] == 1:  # velocity inlet
                g[i, :, :, 0] = self.feq_in[i]

        # 3) curved walls (Bouzidi) + momentum exchange
        F = f.reshape(19, -1)
        G = g.reshape(19, -1)
        force = np.zeros(3)
        for L in self.links:
            if L is None:
                continue
            i, o, c = L['i'], L['o'], L['c']
            fv = F[o, c]
            v = fv.copy()
            if L['lo'].size:
                q = L['q_lo']
                v[L['lo']] = 2.0 * q * fv[L['lo']] + (1.0 - 2.0 * q) * F[o, L['n_lo']]
            if L['hi'].size:
                q = L['q_hi']
                k = L['hi']
                v[k] = fv[k] / (2.0 * q) + (1.0 - 1.0 / (2.0 * q)) * F[i, c[k]]
            G[i, c] = v
            if measure:
                s = float(np.sum(fv + v, dtype=np.float64)) - 2.0 * WT[i] * c.size
                force[0] += s * EX[o]
                force[1] += s * EY[o]
                force[2] += s * EZ[o]
        self.last_force = force

        # 4) regularized collision with Smagorinsky
        M = self.moments
        moments(G, M)
        rho = M[0]
        ux = M[1] / rho
        uy = M[2] / rho
        uz = M[3] / rho
        sp = ux * ux + uy * uy + uz * uz
        fast = sp > 0.09
        if fast.any():
            k = 0.3 / np.sqrt(sp[fast])
            ux[fast] *= k
            uy[fast] *= k
            uz[fast] *= k
        rux, ruy, ruz = rho * ux, rho * uy, rho * uz
        r3 = rho * (1.0 / 3.0)
        sxx = rux * ux
        syy = ruy * uy
        szz = ruz * uz
        sxy = rux * uy
        sxz = rux * uz
        syz = ruy * uz
        pxx = M[4] - sxx - r3
        pyy = M[5] - syy - r3
        pzz = M[6] - szz - r3
        pxy = M[7] - sxy
        pxz = M[8] - sxz
        pyz = M[9] - syz
        Q = np.sqrt(pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz))
        te = 0.5 * (self.tau_cells + np.sqrt(self.tau_sq + (18.0 * 1.41421356 * 0.01) * Q / rho))
        a = 1.0 - 1.0 / te
        mp = self.mprime
        np.add(sxx, a * pxx, out=mp[4])
        np.add(syy, a * pyy, out=mp[5])
        np.add(szz, a * pzz, out=mp[6])
        np.add(sxy, a * pxy, out=mp[7])
        np.add(sxz, a * pxz, out=mp[8])
        np.add(syz, a * pyz, out=mp[9])
        reconstruct(F, rho, (rux, ruy, ruz), mp[4:10])
        F[:, self.solid_idx] = WT[:, None].astype(np.float32)

        if keep_fields:
            self.rho = rho.copy()
            self.u = np.stack([ux, uy, uz])
            self.rho[self.solid_idx] = 1.0
            self.u[:, self.solid_idx] = 0.0
        self.steps += 1
        return force

    # ---------------------------------------------------------------- helpers
    def coefficients(self, force):
        q = 0.5 * self.u0 * self.u0 * self.frontal
        return force / q

    def add_to_average(self):
        """Accumulate the current velocity and density for the time-averaged view."""
        cur = np.concatenate([self.u, self.rho[None]], axis=0)
        if self.avg is None:
            self.avg = cur.astype(np.float64)
            self.avg_n = 1
        else:
            self.avg += cur
            self.avg_n += 1

    def field(self, averaged=True):
        """Velocity + density as a (D, H, W, 4) float32 array [ux, uy, uz, rho]."""
        if averaged and self.avg is not None and self.avg_n > 0:
            a = (self.avg / self.avg_n).astype(np.float32)
        else:
            a = np.concatenate([self.u, self.rho[None]], axis=0).astype(np.float32)
        return np.ascontiguousarray(a.reshape(4, self.D, self.H, self.W).transpose(1, 2, 3, 0))

    def healthy(self):
        r = self.f[:, :, :, :].reshape(19, -1)[:, ::997].sum(axis=0)
        return bool(np.all(np.isfinite(r)) and np.all((r > 0.2) & (r < 5.0)))


# ===================================================================== steadiness judge
class Judge:
    """Port of Slipstream's steadiness logic: readings start after one pass of air;
    the flow is 'steady' when two consecutive half passes agree within 2 %
    (or within their combined averaging uncertainty)."""

    WARM_FT = 1.0
    PREC_MIN = 2.0
    PREC_MAX = 4.0
    PREC_TARGET = 0.01

    def __init__(self, W, u0=U0, precise=False):
        self.FT = W / u0
        self.precise = precise
        self.hist = []  # (steps, cd, cl, cs)
        self.settle = 0  # steps since start
        self.stable_at = None
        self.latch = False
        self.result = None
        self.status = 'warming'
        self.progress = 0.0

    @staticmethod
    def stats(E):
        if not E:
            return None
        s = np.array([h[0] for h in E], dtype=float)
        v = np.array([h[1:] for h in E], dtype=float)
        tot = s.sum()
        m = (v * s[:, None]).sum(0) / tot
        # standard error from 8 consecutive blocks
        run = np.cumsum(s) - s
        bi = np.minimum(7, np.floor(run / tot * 8)).astype(int)
        se = np.zeros(3)
        blocks = []
        for b in range(8):
            k = bi == b
            if k.any():
                blocks.append((v[k] * s[k, None]).sum(0) / s[k].sum())
        if len(blocks) > 2:
            B = np.array(blocks)
            se = np.sqrt(((B - m) ** 2).sum(0) / (len(B) - 1) / len(B))
        return {'tot': tot, 'cd': m[0], 'cl': m[1], 'cs': m[2], 'se': se}

    def add(self, steps, coeffs):
        self.settle += steps
        if self.settle >= self.WARM_FT * self.FT:
            self.hist.append((steps, float(coeffs[0]), float(coeffs[1]), float(coeffs[2])))

    def judge(self):
        """Returns (status, done)."""
        win = 0.5 * self.FT
        warm = self.WARM_FT * self.FT
        tot = sum(h[0] for h in self.hist)
        if tot < 2 * win:
            self.progress = min(0.99, self.settle / (warm + 2 * win))
            self.status = 'warming' if self.settle < warm else 'wake forming'
            return self.status, False
        # older half pass A vs newest half pass B
        k = len(self.hist)
        acc = 0
        while k > 0 and acc < 2 * win:
            k -= 1
            acc += self.hist[k][0]
        AB = self.hist[k:]
        run = 0
        cut = 0
        while cut < len(AB) and run < acc / 2:
            run += AB[cut][0]
            cut += 1
        wa, wb = self.stats(AB[:cut]), self.stats(AB[cut:])
        if wa is None or wb is None:
            return self.status, False
        diff = abs(wb['cd'] - wa['cd'])
        drift = diff / max(0.05, abs(wb['cd']))
        noise = float(np.hypot(wa['se'][0], wb['se'][0]))
        if self.latch and self.stable_at is not None:
            ws = self.stats(self._since_stable()) or wb
            jump = abs(wb['cd'] - ws['cd'])
            steady = jump < max(0.15 * max(0.05, abs(ws['cd'])), 4 * float(np.hypot(wb['se'][0], ws['se'][0])))
        else:
            steady = drift < 0.02 or diff < noise
        self.latch = steady
        if steady and self.stable_at is None:
            self.stable_at = self.settle - wb['tot']
        if not steady:
            self.stable_at = None
        rs = wb
        cover = 0.0
        if self.precise and self.stable_at is not None:
            ws = self.stats(self._since_stable())
            if ws is not None and ws['tot'] >= wb['tot']:
                rs = ws
            cover = rs['tot'] / self.FT
        self.result = rs
        self.drift = drift
        if steady:
            self.status = 'steady'
            self.progress = 1.0
            if not self.precise:
                return 'steady', True
            rel = rs['se'][0] / max(0.05, abs(rs['cd']))
            done = cover >= self.PREC_MAX or (cover >= self.PREC_MIN and rel <= self.PREC_TARGET)
            self.progress = min(1.0, cover / self.PREC_MIN)
            return 'precise average', done
        self.status = 'drifting %d%%' % round(drift * 100)
        self.progress = max(0.9, min(0.98, 1 - drift))
        return self.status, False

    def _since_stable(self):
        pos = self.settle
        r = []
        for h in reversed(self.hist):
            if pos - h[0] < self.stable_at:
                break
            r.insert(0, h)
            pos -= h[0]
        return r
