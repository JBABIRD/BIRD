# SPDX-License-Identifier: MIT
# FluidX3D backend for Slipstream Aero: download, patch, build and run FluidX3D, then read its results.
#
# FluidX3D (https://github.com/ProjectPhysX/FluidX3D, (c) Dr. Moritz Lehmann) is NOT bundled with this add-on.
# It is cloned into a private folder on the user's machine, used under its own license (non-commercial use only),
# and its src/setup.cpp + src/defines.hpp are replaced/patched there (an altered source version, marked as such).
#
# Grid conventions
#   "tunnel" grid (used by the add-on's visuals):  x = along the flow, y = up, z = across; cell i has its centre at i+0.5
#   FluidX3D grid:                                  x = across, y = along the flow, z = up; cell i has its centre at i
#   FX = (tunnel.z - 0.5, tunnel.x - 0.5, tunnel.y - 0.5)
# No Blender imports here, so it can be tested on its own.

import hashlib
import os
import re
import shutil
import struct
import subprocess
import sys
import threading
import time

import numpy as np

FX_REPO = "https://github.com/ProjectPhysX/FluidX3D"
HERE = os.path.dirname(os.path.abspath(__file__))
SETUP_TEMPLATE = os.path.join(HERE, "fluidx3d", "slipstream_setup.cpp")
SETUP_VERSION = "7"

NU_AIR = 1.48e-5
RHO_AIR = 1.225
LBM_U = 0.075  # lattice inflow speed (as in the FluidX3D car examples)

# run length in "car lengths of air" (warm-up, averaging) and share of the VRAM budget, per quality preset
# Presets are defined by grid cells along the model, so every computer computes the same grid and gets the same
# numbers (and the calibration below stays valid); a bigger GPU just runs them faster. MAX fills the GPU budget.
QUALITY = {
    'PREVIEW': dict(cells=90, warm=3.0, avg=2.0),
    'STANDARD': dict(cells=145, warm=4.0, avg=4.0),
    'FINE': dict(cells=180, warm=4.0, avg=6.0),
    'MAX': dict(vram_share=1.0, warm=4.0, avg=6.0),
}
# Calibration: factor = reference drag / simulated drag at the same quality (RTX 4070 tests, Nov 2026).
# FluidX3D has no wall model, so raw drag reads ~2-3x high on these grids; how much depends on the body type.
#  CAR   - DrivAerML run 1 (open dataset, CC-BY-SA; realistic car with wheels, mirrors, detailed underbody; static
#          wheels, fixed floor, 140 km/h). Reference: its hybrid RANS-LES result Cd*A = 0.675 m^2 (that CFD reads
#          ~7% above the wind tunnel on the DrivAer baseline).
#  BLUFF - Ahmed body, 25 deg slant, fixed floor, 216 km/h; wind-tunnel Cd ~0.292 on 0.112 m^2.
DRIVAER_CDA = 0.6747
AHMED_CD = 0.292
# reference / simulated drag, keyed by the grid cells along the model in each calibration run
CALIBRATIONS = {
    'CAR': {87: DRIVAER_CDA / 1.246, 138: DRIVAER_CDA / 1.289, 174: DRIVAER_CDA / 1.257},
    'BLUFF': {91: AHMED_CD / 0.834, 144: AHMED_CD / 0.768, 182: AHMED_CD / 0.735},
}


def calibration(profile, cells_along):
    """Calibration factor for a run with `cells_along` grid cells along the model, interpolated between the tested
    resolutions. Returns (factor or None, note). Outside the tested range the nearest factor is used and flagged."""
    table = CALIBRATIONS.get(profile)
    if not table:
        return None, ""
    xs = sorted(table)
    ys = [table[x] for x in xs]
    c = float(cells_along)
    note = ""
    if c > xs[-1] * 1.1:
        note = ("Calibration was measured up to %d cells along the model; this run has %d, so the nearest factor is "
                "used and the calibrated value is less certain." % (xs[-1], round(c)))
    elif c < xs[0] * 0.9:
        note = "This grid is coarser than any calibration run (%d cells along the model): numbers are rough." % round(c)
    return float(np.interp(c, xs, ys)), note


# tunnel size around the model: (upstream, downstream) in model lengths, width/height in model widths/heights
TUNNEL = {
    'COMPACT': dict(up=1.0, down=2.5, width=3.5, height=3.0),
    'STANDARD': dict(up=1.5, down=3.0, width=5.0, height=4.5),
    'LARGE': dict(up=2.0, down=4.0, width=7.0, height=6.0),
}


def default_install_dir():
    base = os.environ.get('LOCALAPPDATA') or os.path.join(os.path.expanduser('~'), '.local', 'share')
    return os.path.join(base, 'SlipstreamAero', 'FluidX3D')


def bytes_per_cell(precision='FP16S'):
    """Device memory per cell for D3Q19 + FORCE_FIELD (FluidX3D bytes_per_cell_device)."""
    ddf = 2 if precision in ('FP16S', 'FP16C') else 4
    return 19 * ddf + 17 + 12


# ===================================================================================================== install/build
def _run(cmd, cwd=None, log=print, timeout=None):
    log('> ' + (' '.join(cmd) if isinstance(cmd, (list, tuple)) else cmd))
    flags = 0x08000000 if sys.platform == 'win32' else 0  # CREATE_NO_WINDOW
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         creationflags=flags)
    out = []
    for raw in iter(p.stdout.readline, b''):
        line = raw.decode('utf-8', 'replace').rstrip()
        out.append(line)
        log(line)
    p.wait(timeout=timeout)
    return p.returncode, '\n'.join(out)


def clone(fx_dir, log=print):
    if os.path.isfile(os.path.join(fx_dir, 'src', 'lbm.cpp')):
        return True
    git = shutil.which('git')
    if not git:
        raise RuntimeError("git was not found. Install Git, or download FluidX3D as a zip from %s and set its folder "
                           "in the add-on preferences." % FX_REPO)
    os.makedirs(os.path.dirname(fx_dir), exist_ok=True)
    code, out = _run([git, 'clone', '--depth', '1', FX_REPO, fx_dir], log=log)
    if code != 0:
        raise RuntimeError("git clone failed:\n" + out[-800:])
    return True


DEFINES_ON = ['D3Q19', 'SRT', 'FORCE_FIELD', 'EQUILIBRIUM_BOUNDARIES', 'MOVING_BOUNDARIES', 'SUBGRID']
DEFINES_OFF = ['D2Q9', 'D3Q15', 'D3Q27', 'TRT', 'BENCHMARK', 'VOLUME_FORCE', 'SURFACE', 'TEMPERATURE', 'PARTICLES',
               'INTERACTIVE_GRAPHICS', 'INTERACTIVE_GRAPHICS_ASCII', 'GRAPHICS']


def patch_defines(text, precision='FP16S'):
    """Switch #define lines in FluidX3D's defines.hpp on/off for the Slipstream setup."""
    on = set(DEFINES_ON)
    off = set(DEFINES_OFF)
    for p in ('FP16S', 'FP16C'):
        (on if p == precision else off).add(p)
    out = []
    for line in text.splitlines():
        m = re.match(r'^(\s*)(//\s*)?#define\s+([A-Z0-9_]+)\b(.*)$', line)
        if m and (m.group(3) in on or m.group(3) in off) and not m.group(3).startswith('GRAPHICS_'):
            name = m.group(3)
            rest = m.group(4)
            line = ('#define ' if name in on else '//#define ') + name + rest
        out.append(line)
    return '\n'.join(out) + '\n'


KERNEL_FORCE_OLD = """	float Fb=1.0f, fx=0.0f, fy=0.0f, fz=0.0f;
	calculate_rho_u(fhn, &Fb, &fx, &fy, &fz); // abuse calculate_rho_u() method for calculating force
	store3(F, n, 2.0f*Fb*(float3)(fx, fy, fz)); // 2x because fi are reflected on solid boundary cells (bounced-back)"""
KERNEL_FORCE_NEW = """	float fx=0.0f, fy=0.0f, fz=0.0f; // ALTERED (Slipstream Aero): momentum exchange over links from fluid cells only.
	for(uint i=1u; i<def_velocity_set; i++) { // fhn[i] moves along c_i and came from the neighbour opposite to c_i
		const uxx jo = j[i%2u==1u ? i+1u : i-1u]; // that neighbour; links from other solid cells (moving road, spinning
		if((flags[jo]&TYPE_BO)==TYPE_S) continue; // wheels: constant equilibrium DDFs) would add a false constant force
		fx += (float)c(i)*fhn[i]; fy += (float)c(def_velocity_set+i)*fhn[i]; fz += (float)c(2u*def_velocity_set+i)*fhn[i];
	}
	store3(F, n, 2.0f*(float3)(fx, fy, fz)); // 2x because fi are reflected on solid boundary cells (bounced-back)"""


def patch_kernel(text):
    """Force field from fluid links only (see KERNEL_FORCE_NEW). Raises if FluidX3D changed this code."""
    if KERNEL_FORCE_NEW in text:
        return text
    if KERNEL_FORCE_OLD not in text:
        raise RuntimeError("This FluidX3D version computes surface forces differently than the add-on expects "
                           "(kernel.cpp, update_force_field). Please report this to the add-on author.")
    return text.replace(KERNEL_FORCE_OLD, KERNEL_FORCE_NEW)


def install_setup(fx_dir, precision='FP16S'):
    """Put the Slipstream setup into the checkout and patch defines. Returns a stamp identifying the build."""
    src = os.path.join(fx_dir, 'src')
    setup_cpp = os.path.join(src, 'setup.cpp')
    defines = os.path.join(src, 'defines.hpp')
    kernel = os.path.join(src, 'kernel.cpp')
    for f in (setup_cpp, defines, kernel):
        if os.path.exists(f) and not os.path.exists(f + '.orig'):
            shutil.copy2(f, f + '.orig')  # keep the author's originals next to the altered files
    with open(SETUP_TEMPLATE, 'r', encoding='utf-8') as f:
        setup_text = f.read()
    with open(defines + '.orig', 'r', encoding='utf-8') as f:
        defines_text = patch_defines(f.read(), precision)
    defines_text = ("// ALTERED by the Slipstream Aero Blender add-on: extensions switched for the wind tunnel setup.\n"
                    "// The original file is kept as defines.hpp.orig.\n") + defines_text
    with open(kernel + '.orig', 'r', encoding='utf-8') as f:
        kernel_text = ("// ALTERED by the Slipstream Aero Blender add-on: update_force_field() counts only links from fluid "
                       "cells.\n// The original file is kept as kernel.cpp.orig.\n") + patch_kernel(f.read())
    for path, text in ((setup_cpp, setup_text), (defines, defines_text), (kernel, kernel_text)):
        old = open(path, 'r', encoding='utf-8').read() if os.path.exists(path) else None
        if old != text:
            with open(path, 'w', encoding='utf-8', newline='\n') as f:
                f.write(text)
    return hashlib.sha1((SETUP_VERSION + setup_text + defines_text + kernel_text).encode()).hexdigest()[:16]


def exe_path(fx_dir):
    return os.path.join(fx_dir, 'bin', 'FluidX3D.exe' if sys.platform == 'win32' else 'FluidX3D')


def find_msbuild():
    """Locate MSBuild with a C++ toolset. Returns (msbuild.exe, platform toolset) or (None, None)."""
    vswhere = os.path.expandvars(r'%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe')
    roots = []
    if os.path.exists(vswhere):
        try:
            out = subprocess.run([vswhere, '-all', '-products', '*', '-requires',
                                  'Microsoft.VisualStudio.Component.VC.Tools.x86.x64', '-property', 'installationPath'],
                                 capture_output=True, text=True, timeout=30).stdout
            roots = [l.strip() for l in out.splitlines() if l.strip()]
        except Exception:
            roots = []
    best = None
    for root in roots:
        msb = os.path.join(root, 'MSBuild', 'Current', 'Bin', 'MSBuild.exe')
        if not os.path.exists(msb):
            continue
        import glob
        sets = sorted({os.path.basename(p) for p in glob.glob(os.path.join(
            root, 'MSBuild', 'Microsoft', 'VC', '*', 'Platforms', 'x64', 'PlatformToolsets', 'v*'))})
        if not sets or not glob.glob(os.path.join(root, 'VC', 'Tools', 'MSVC', '*')):
            continue
        ts = 'v142' if 'v142' in sets else sets[-1]
        if best is None or ts > best[1]:
            best = (msb, ts)
    return best if best else (None, None)


def build(fx_dir, precision='FP16S', log=print, force=False):
    """Compile FluidX3D with the Slipstream setup (skipped if nothing changed). Returns the executable path."""
    stamp = install_setup(fx_dir, precision)
    stamp_file = os.path.join(fx_dir, 'bin', 'slipstream_build.txt')
    exe = exe_path(fx_dir)
    if not force and os.path.exists(exe) and os.path.exists(stamp_file) and open(stamp_file).read().strip() == stamp:
        log("FluidX3D is up to date.")
        return exe
    os.makedirs(os.path.join(fx_dir, 'bin'), exist_ok=True)
    if sys.platform == 'win32':
        msb, toolset = find_msbuild()
        if not msb:
            raise RuntimeError("No Visual Studio C++ build tools were found. Install 'Build Tools for Visual Studio' "
                               "with the 'Desktop development with C++' workload, then try again.")
        code, out = _run([msb, os.path.join(fx_dir, 'FluidX3D.sln'), '/p:Configuration=Release', '/p:Platform=x64',
                          '/p:PlatformToolset=' + toolset, '/m', '/nologo', '/v:minimal'], cwd=fx_dir, log=log)
    else:
        gxx = shutil.which('g++') or shutil.which('clang++')
        if not gxx:
            raise RuntimeError("No C++ compiler (g++) found.")
        srcs = sorted(os.path.join('src', f) for f in os.listdir(os.path.join(fx_dir, 'src')) if f.endswith('.cpp'))
        cmd = [gxx] + srcs + ['-o', os.path.join('bin', 'FluidX3D'), '-std=c++17', '-pthread', '-O', '-Wno-comment',
                              '-I./src/OpenCL/include']
        cmd += ['-framework', 'OpenCL'] if sys.platform == 'darwin' else ['-L./src/OpenCL/lib', '-lOpenCL']
        code, out = _run(cmd, cwd=fx_dir, log=log)
    if code != 0 or not os.path.exists(exe):
        tail = '\n'.join([l for l in out.splitlines() if 'error' in l.lower()][-8:]) or out[-800:]
        raise RuntimeError("Building FluidX3D failed:\n" + tail)
    with open(stamp_file, 'w') as f:
        f.write(stamp)
    return exe


# ===================================================================================================== case planning
class Plan:
    """Grid size, units and run length for one model.

    ext : model extents in tunnel axes (length along flow, height, width) in world units
    mpu : metres per world unit (real size / scene size)
    """

    def __init__(self, ext, mpu, speed_kmh, vram_mb, quality='STANDARD', tunnel='STANDARD',
                 ground='MOVING', gap=0.0, precision='FP16S', max_cells=None):
        q, t = QUALITY[quality], TUNNEL[tunnel]
        L, Hm, Wm = (max(float(e), 1e-6) for e in ext)
        self.mpu = float(mpu)  # metres per world unit
        Lm, Hm, Wm = L * self.mpu, Hm * self.mpu, Wm * self.mpu
        gap_m = max(0.0, gap)
        self.box_m = np.array([(t['up'] + 1.0 + t['down']) * Lm,             # along flow
                               max(t['height'] * Hm, Hm + gap_m + 2 * Hm),   # up
                               max(t['width'] * Wm, Wm + 2 * Hm)])            # across
        if ground == 'NONE':
            self.box_m[1] = max(self.box_m[1], t['height'] * Hm * 2)
        budget_cells = vram_mb * 1048576.0 / bytes_per_cell(precision)
        if max_cells:
            budget_cells = min(budget_cells, max_cells)
        self.reduced = False
        if 'cells' in q:  # fixed resolution: the same grid on every computer
            self.dx = Lm / float(q['cells'])
            if np.prod(np.floor(self.box_m / self.dx)) > budget_cells:  # does not fit: coarsen to the budget
                self.dx = float((np.prod(self.box_m) / budget_cells) ** (1.0 / 3.0))
                self.reduced = True
        else:  # MAX: as many cells as the GPU budget allows
            self.dx = float((np.prod(self.box_m) / (budget_cells * q.get('vram_share', 1.0))) ** (1.0 / 3.0))
        self.memory_mb = 0.0  # set below
        W, H, D = (np.maximum(16, np.floor(self.box_m / self.dx)).astype(int))
        self.W, self.H, self.D = int(W), int(H), int(D)  # tunnel grid: along, up, across
        self.N = self.W * self.H * self.D
        self.memory_mb = self.N * bytes_per_cell(precision) / 1048576.0
        self.cells_per_m = 1.0 / self.dx
        self.L_cells = Lm / self.dx
        self.Lm, self.Hm, self.Wm = Lm, Hm, Wm
        self.up_m = t['up'] * Lm
        self.gap_m = gap_m
        self.ground = ground
        self.speed = speed_kmh / 3.6
        self.re = self.speed * Lm / NU_AIR
        self.lbm_u = LBM_U
        self.lbm_nu = self.lbm_u * self.L_cells / self.re
        steps_per_L = self.L_cells / self.lbm_u
        self.steps_per_L = steps_per_L
        self.avg_start = int(round(q['warm'] * steps_per_L))
        self.steps = int(round((q['warm'] + q['avg']) * steps_per_L))
        self.report_every = max(10, int(steps_per_L / 60))
        # ~40 field samples over the averaging window: each sample copies the whole flow field off the GPU, which at
        # 90 M cells cost ~40% of the run time when sampled 25x per model length
        avg_steps = self.steps - self.avg_start
        self.avg_every = self.report_every * max(1, int(round(avg_steps / 40.0 / self.report_every)))
        self.ds = max(1, int(np.ceil((self.N / 16.0e6) ** (1.0 / 3.0))))  # exported field <= ~16 M cells (Fine: 2x2x2)
        self.blockage = (Hm * Wm * 0.8) / (self.box_m[1] * self.box_m[2])  # rough; measured value comes later

    def summary(self):
        return ("%d x %d x %d = %.1f M cells (%.1f GB), %.1f mm cells, model %d cells long, Re %.2g, %d steps"
                % (self.W, self.H, self.D, self.N / 1e6, self.memory_mb / 1024, self.dx * 1000, round(self.L_cells),
                   self.re, self.steps))

    def placement(self, mn, mx):
        """World->tunnel-grid transform pieces for a model with rotated bounds mn/mx (tunnel axes, world units).
        Returns scale s (cells per world unit) and translation t so that grid = s * (R p) + t."""
        s = self.mpu * self.cells_per_m
        cx = self.up_m * self.cells_per_m  # model front position (cells)
        if self.ground == 'NONE':
            y0 = (self.H - (mx[1] - mn[1]) * s) / 2.0
        else:
            y0 = 1.0 + self.gap_m * self.cells_per_m  # top of the road cell layer is at tunnel y = 1
        z_mid = self.D / 2.0
        t = np.array([cx - s * mn[0], y0 - s * mn[1], z_mid - s * (mn[2] + mx[2]) / 2.0])
        return s, t


def tunnel_to_fx(p):
    p = np.asarray(p, dtype=np.float64)
    return np.stack([p[..., 2] - 0.5, p[..., 0] - 0.5, p[..., 1] - 0.5], axis=-1)


def tunnel_dir_to_fx(v):
    v = np.asarray(v, dtype=np.float64)
    return np.stack([v[..., 2], v[..., 0], v[..., 1]], axis=-1)


def write_stl(path, tris):
    """Binary STL from (n, 3, 3) triangles."""
    tris = np.asarray(tris, dtype=np.float32)
    n = len(tris)
    rec = np.zeros(n, dtype=[('n', '<f4', 3), ('v', '<f4', (3, 3)), ('a', '<u2')])
    nrm = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    ln = np.linalg.norm(nrm, axis=1, keepdims=True)
    rec['n'] = nrm / np.where(ln > 0, ln, 1)
    rec['v'] = tris
    with open(path, 'wb') as f:
        f.write(b'Slipstream Aero export for FluidX3D'.ljust(80, b' '))
        f.write(struct.pack('<I', n))
        f.write(rec.tobytes())


def prepare_geometry(G, plan, probes=None, normals=None, close_m=0.01):
    """Voxelize the model robustly in tunnel axes and choose one air cell per surface probe.

    G       : (n, 3, 3) triangles in tunnel grid coordinates
    probes  : (m, 3) vertex positions in tunnel grid coordinates; normals (m, 3) (either orientation is fine)
    Returns dict(origin_fx, mask_fx, probe_cells (uint64, all-ones = none), info)."""
    from . import voxel
    dims = (plan.W, plan.H, plan.D)
    lo, mask, info = voxel.robust_solid(G, dims)  # mask indexed [x_flow][y_up][z_across]
    # Leak check: imported game/Sketchfab models often have panel gaps, so the outside air floods the cabin and the
    # body comes out hollow. Seal gaps up to ~2 * close_m by morphological closing, but only use the sealed body if
    # it is clearly bigger (leaky mesh); watertight meshes keep exactly the geometry the calibration was made with.
    close = max(1, int(np.ceil(close_m / (plan.dx / 2.0)))) if close_m and close_m > 0 else 0
    if close:
        lo2, mask2, info2 = voxel.robust_solid(G, dims, close=close)
        v_open, v_sealed = float(mask.sum()), float(mask2.sum())
        info['volume_open_m3'] = v_open * plan.dx ** 3
        if v_sealed > 1.15 * max(v_open, 1.0):
            lo, mask, info = lo2, mask2, dict(info2, sealed=True, volume_open_m3=v_open * plan.dx ** 3)
    if plan.ground != 'NONE' and lo[1] == 0:
        mask[:, 0, :] = False  # the road layer is set by FluidX3D itself
    hi = lo + np.array(mask.shape)
    cells = None
    if probes is not None and len(probes):
        p = np.asarray(probes, dtype=np.float64)
        nrm = np.asarray(normals, dtype=np.float64)
        nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1), 1e-12)[:, None]
        cells = np.full(len(p), np.iinfo(np.uint64).max, dtype=np.uint64)
        todo = np.ones(len(p), dtype=bool)
        for d in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0):
            for sgn in (1.0, -1.0):  # outward first, then the other side (soup meshes have mixed normals)
                idx = np.flatnonzero(todo)
                if idx.size == 0:
                    break
                q = np.floor(p[idx] + sgn * d * nrm[idx]).astype(np.int64)
                inside = np.all((q >= 0) & (q < np.array(dims)), axis=1)
                if plan.ground != 'NONE':
                    inside &= q[:, 1] >= 1
                ok = inside.copy()
                inb = inside & np.all((q >= lo) & (q < hi), axis=1)
                if inb.any():
                    r = q[inb] - lo
                    ok[np.flatnonzero(inb)] &= ~mask[r[:, 0], r[:, 1], r[:, 2]]
                sel = idx[ok]
                qs = q[ok]
                # FluidX3D linear index: x = across, y = flow, z = up
                cells[sel] = (qs[:, 2] + (qs[:, 0] + qs[:, 1] * plan.W) * plan.D).astype(np.uint64)
                todo[sel] = False
        info['probes_found'] = int((~todo).sum())
        info['probes'] = int(len(p))
    # tunnel [x_flow][y_up][z_across] -> FluidX3D memory order [z_up][y_flow][x_across], origin (x, y, z) in FX axes
    mask_fx = np.ascontiguousarray(mask.transpose(1, 0, 2))
    origin_fx = np.array([lo[2], lo[0], lo[1]], dtype=np.uint32)
    size_fx = np.array([mask.shape[2], mask.shape[0], mask.shape[1]], dtype=np.uint32)
    info['volume_m3'] = float(mask.sum()) * plan.dx ** 3
    return dict(origin_fx=origin_fx, size_fx=size_fx, mask_fx=mask_fx, probe_cells=cells, info=info)


# ====================================================================================================== wheels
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
    pts = np.unique(np.round(pts, 4), axis=0)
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
    return len(np.unique(((a + np.pi) / (2 * np.pi) * bins).astype(int) % bins)) / float(bins), on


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


def wheels_fx(wheels):
    """Wheel lines for slipstream_case.txt in FluidX3D coordinates: centre x y z, radius, lateral x0 x1 (cells)."""
    out = []
    for w in wheels:
        c = tunnel_to_fx(np.array(w['c']))
        out.append("%.4f %.4f %.4f %.4f %.4f %.4f" % (c[0], c[1], c[2], w['r'], w['z0'] - 0.5, w['z1'] - 0.5))
    return out


# ====================================================================================================== case files
def write_case(fx_dir, case_dir, plan, tris_fx, geometry=None, wheels=None):
    os.makedirs(case_dir, exist_ok=True)
    for f in ('stop', 'field.bin', 'probes_out.bin', 'forces.csv', 'info.txt', 'solid.bin', 'probe_cells.bin',
              'probes.bin', 'unstable.txt', 'umax.csv'):
        p = os.path.join(case_dir, f)
        if os.path.exists(p):
            os.remove(p)
    write_stl(os.path.join(case_dir, 'model.stl'), tris_fx)  # kept for reference / FluidX3D's own voxelizer
    if geometry is not None:
        with open(os.path.join(case_dir, 'solid.bin'), 'wb') as f:
            f.write(np.concatenate([geometry['origin_fx'], geometry['size_fx']]).astype('<u4').tobytes())
            f.write(geometry['mask_fx'].astype(np.uint8).tobytes())
        if geometry.get('probe_cells') is not None:
            with open(os.path.join(case_dir, 'probe_cells.bin'), 'wb') as f:
                f.write(struct.pack('<I', len(geometry['probe_cells'])))
                f.write(geometry['probe_cells'].astype('<u8').tobytes())
    ground = {'NONE': 0, 'MOVING': 1, 'FIXED': 2}[plan.ground]
    d = case_dir.replace('\\', '/').rstrip('/') + '/'
    lines = ["# written by Slipstream Aero",
             "dir=" + d, "nx=%d" % plan.D, "ny=%d" % plan.W, "nz=%d" % plan.H,
             "lbm_u=%.9g" % plan.lbm_u, "lbm_nu=%.9g" % plan.lbm_nu,
             "steps=%d" % plan.steps, "avg_start=%d" % plan.avg_start, "avg_every=%d" % plan.avg_every,
             "report_every=%d" % plan.report_every, "ground=%d" % ground, "ds=%d" % plan.ds]
    if os.environ.get('SLIPSTREAM_DEBUG') == '1':  # extra diagnostics in the solver (slower)
        lines.append("debug=1")
    if wheels and plan.ground == 'MOVING':  # spinning wheels match the road, so the road can move under the whole car
        lines += ["wheels=%d" % len(wheels), "road_still=0"]
        lines += ["wheel%d=%s" % (i, w) for i, w in enumerate(wheels_fx(wheels))]
    os.makedirs(os.path.join(fx_dir, 'bin'), exist_ok=True)
    with open(os.path.join(fx_dir, 'bin', 'slipstream_case.txt'), 'w', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


# ===================================================================================================== running
class Runner:
    """Runs FluidX3D in the background and parses its progress lines."""

    LINE = re.compile(r'SLIPSTREAM t=(\d+) T=(\d+)')  # FluidX3D wraps long console lines, so match only the start

    def __init__(self, exe, case_dir, log=None):
        self.exe, self.case_dir = exe, case_dir
        self.log = log or (lambda s: None)
        self.t = 0
        self.T = 1
        self.start_time = None
        self.lines = []
        self.error = None
        self.done = False
        self.stopped = False
        self.proc = None
        self.frontal = None

    def start(self):
        flags = 0x08000000 if sys.platform == 'win32' else 0
        self.proc = subprocess.Popen([self.exe], cwd=os.path.dirname(self.exe), stdout=subprocess.PIPE,
                                     stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, creationflags=flags)
        self.start_time = time.time()
        th = threading.Thread(target=self._read, daemon=True)
        th.start()
        self.thread = th

    def _read(self):
        buf = b''
        try:
            while True:
                chunk = self.proc.stdout.read1(4096) if hasattr(self.proc.stdout, 'read1') else self.proc.stdout.read(4096)
                if not chunk:
                    break
                buf += chunk
                parts = re.split(rb'[\r\n]+', buf)
                buf = parts.pop()
                for p in parts:
                    self._line(re.sub(r'\x1b\[[0-9;]*m', '', p.decode('utf-8', 'replace')).strip())
            if buf:
                self._line(buf.decode('utf-8', 'replace').strip())
        finally:
            self.proc.wait()
            if self.error is None and not self.done:
                self.error = "FluidX3D exited (code %s) without finishing. Last output:\n%s" % (
                    self.proc.returncode, '\n'.join(self.lines[-12:]))
            self.done = True

    def _line(self, s):
        if not s:
            return
        if 'SLIPSTREAM' in s or 'Error' in s or 'error' in s or 'Info' in s or 'Warning' in s:
            self.lines.append(s)
            self.lines = self.lines[-200:]
            self.log(s)
        m = self.LINE.search(s)
        if m:
            self.t, self.T = int(m.group(1)), int(m.group(2))
        elif 'SLIPSTREAM done' in s:
            self.done = True
            self.stopped = '(stopped)' in s
        elif 'SLIPSTREAM error' in s:
            self.error = s.split('SLIPSTREAM error:')[-1].strip()
        elif s.startswith('Error') or 'Error:' in s:
            self.error = s
        elif 'SLIPSTREAM start' in s:
            m2 = re.search(r'frontal=(\d+)', s)
            if m2:
                self.frontal = int(m2.group(1))

    @property
    def progress(self):
        return min(1.0, self.t / max(1, self.T))

    def eta(self):
        if not self.start_time or self.t <= 0:
            return None
        el = time.time() - self.start_time
        return el / max(1e-9, self.progress) - el

    def stop(self):
        with open(os.path.join(self.case_dir, 'stop'), 'w') as f:
            f.write('stop')

    def kill(self):
        if self.proc and self.proc.poll() is None:
            self.proc.kill()


# ===================================================================================================== results
# True force on the spinning-wheel cells = FluidX3D's force field - wheel_corr (Ladd's moving-wall bounce-back sends
# 6*w*(c.u) back into the air on every link, which the force field counts as if the air had pushed it).
WHEEL_CORR_SIGN = -1.0


def read_forces_raw(case_dir):
    path = os.path.join(case_dir, 'forces.csv')
    if not os.path.exists(path):
        return np.zeros((0, 4))
    try:
        return np.loadtxt(path, delimiter=',', skiprows=1, ndmin=2)
    except ValueError:
        return np.zeros((0, 4))


def wheel_correction(case_dir):
    for line in open(os.path.join(case_dir, 'info.txt'), encoding='utf-8', errors='replace') \
            if os.path.exists(os.path.join(case_dir, 'info.txt')) else []:
        if line.startswith('wheel_corr='):
            return np.array([float(v) for v in line.split('=', 1)[1].split()[:3]])
    return np.zeros(3)


def read_forces(case_dir):
    """t, Fx, Fy, Fz on the whole body (lattice units). With spinning wheels, the still body and the corrected force
    on the moving wheel cells are added up."""
    a = read_forces_raw(case_dir)
    if a.ndim == 2 and a.shape[1] >= 7:
        a = np.column_stack([a[:, 0], a[:, 1:4] + a[:, 4:7] + WHEEL_CORR_SIGN * wheel_correction(case_dir)])
    return a


def unstable_step(case_dir, forces=None):
    """Time step at which the run went unstable (NaN), or None."""
    path = os.path.join(case_dir, 'unstable.txt')
    if os.path.exists(path):
        for line in open(path, encoding='utf-8', errors='replace'):
            if line.startswith('t='):
                return int(line[2:].strip() or 0)
        return 0
    f = read_forces(case_dir) if forces is None else forces
    if len(f) and not np.all(np.isfinite(f[-1])):
        return int(f[-1, 0]) if np.isfinite(f[-1, 0]) else 0
    return None


def coefficient_stats(forces, plan, frontal_cells, start=None):
    """Mean and ± (8-block standard error) of Cd, Cl, Cs over the averaging window."""
    start = plan.avg_start if start is None else start
    q = 0.5 * plan.lbm_u ** 2 * max(1, frontal_cells)
    sel = forces[forces[:, 0] >= start] if len(forces) else forces
    if len(sel) < 4:
        sel = forces[len(forces) // 2:] if len(forces) else forces
    if len(sel) == 0:
        return None
    C = np.stack([sel[:, 2] / q, sel[:, 3] / q, sel[:, 1] / q], axis=1)  # drag (+y), lift (+z), side (x)
    m = C.mean(0)
    blocks = np.array_split(C, min(8, len(C)))
    B = np.array([b.mean(0) for b in blocks if len(b)])
    se = np.sqrt(((B - m) ** 2).sum(0) / max(1, len(B) - 1) / len(B)) if len(B) > 2 else np.zeros(3)
    half = len(C) // 2
    drift = abs(C[half:, 0].mean() - C[:half, 0].mean()) / max(0.05, abs(m[0])) if half >= 2 else 0.0
    return {'cd': m[0], 'cl': m[1], 'cs': m[2], 'se': se, 'n': len(C), 'drift': drift}


def read_info(case_dir):
    out = {}
    p = os.path.join(case_dir, 'info.txt')
    if os.path.exists(p):
        for line in open(p):
            if '=' in line:
                k, v = line.strip().split('=', 1)
                out[k] = v
    return out


def read_field(case_dir):
    """Averaged field on the down-sampled grid, converted to tunnel axes: (D, H, W, 4) [u_flow, u_up, u_across, rho]
    plus a solid mask (D, H, W)."""
    with open(os.path.join(case_dir, 'field.bin'), 'rb') as f:
        magic, bx, by, bz, ds, samples = struct.unpack('<6I', f.read(24))
        if magic != 0x58464C53:
            raise RuntimeError("field.bin has an unknown format")
        nb = bx * by * bz
        data = np.frombuffer(f.read(nb * 16), dtype='<f4').reshape(bz, by, bx, 4)
        solid = np.frombuffer(f.read(nb), dtype=np.uint8).reshape(bz, by, bx)
    # FX [z_up][y_flow][x_across] -> tunnel [across][up][flow]
    field = np.ascontiguousarray(data.transpose(2, 0, 1, 3)[..., [1, 2, 0, 3]])
    solid = np.ascontiguousarray(solid.transpose(2, 0, 1)).astype(bool)
    return field, solid, ds, samples


def read_probes(case_dir):
    p = os.path.join(case_dir, 'probes_out.bin')
    if not os.path.exists(p):
        return None
    with open(p, 'rb') as f:
        n = struct.unpack('<I', f.read(4))[0]
        return np.frombuffer(f.read(4 * n), dtype='<f4').copy()
