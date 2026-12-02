# SPDX-License-Identifier: MIT
# FluidX3D backend for BIRDaero: download, patch, build and run FluidX3D, then read its results.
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
import json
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
SETUP_TEMPLATE = os.path.join(HERE, "fluidx3d", "birdaero_setup.cpp")
SETUP_VERSION = "8"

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
    # v0.9.0, experimental: a Standard run of the whole tunnel, then a box around the model with ~2.5x finer cells
    # whose faces take the coarse run's averaged flow (one-way nesting). The fine pass starts from the coarse flow, so
    # it needs less warm-up.
    'ZOOM': dict(cells=360, coarse='STANDARD', warm=2.0, avg=4.0, zoom=True),
}
# the fine box of a Zoom run around the model: ahead / behind in model lengths, height in model heights (from the
# road), to each side in model heights
ZOOM_BOX = dict(ahead=0.5, behind=1.5, height=2.1, side=0.6)
# Calibration: factor = reference drag / simulated drag at the same quality (RTX 4070 tests, Nov 2026).
# FluidX3D has no wall model, so raw drag reads ~2-3x high on these grids; how much depends on the body type.
#  CAR   - DrivAerML run 1 (open dataset, CC-BY-SA; realistic car with wheels, mirrors, detailed underbody; static
#          wheels, fixed floor, 140 km/h). Reference: its hybrid RANS-LES result Cd*A = 0.675 m^2 (that CFD reads
#          ~7% above the wind tunnel on the DrivAer baseline).
#  BLUFF - Ahmed body, 25 deg slant, fixed floor, 216 km/h; wind-tunnel Cd ~0.292 on 0.112 m^2.
DRIVAER_CDA = 0.6747
AHMED_CD = 0.292
# reference / simulated drag, keyed by the grid cells along the model in each calibration run
CAR_SHAPE_SCALE = 1.0
CALIBRATIONS = {
    # DrivAerML run 1 at each grid, scaled by CAR_SHAPE_SCALE. v0.6.3 used 0.95 (five DrivAerML variants averaged
    # 0.944x run 1's factor; three electric cars 0.966x). v0.7.1: 12 electric real cars (Taycan, Zeekr 7X, ID.4,
    # Kona, Ioniq 9, Ioniq 6, Elroq, Peaq, Polestar 2/3/4, EV5) need 1.004x +/- 0.07 of run 1's factor -> 1.0.
    'CAR': {87: CAR_SHAPE_SCALE * DRIVAER_CDA / 1.246, 138: CAR_SHAPE_SCALE * DRIVAER_CDA / 1.289,
            174: CAR_SHAPE_SCALE * DRIVAER_CDA / 1.257},
    'BLUFF': {91: AHMED_CD / 0.834, 144: AHMED_CD / 0.768, 182: AHMED_CD / 0.735},
}


# reference / simulated drag of Zoom runs (fine box ~360 cells along the model). Fitted on five real cars with
# published Cd on the moving road (Octavia, Octavia Combi, Kona Electric, Polestar 3, Ioniq 6; 30 Nov 2026):
# 0.646 +/- 0.032 (5 %), mean error 3.8 % - as good as Fine on the same cars (3.7 %). DrivAerML run 1 (fixed floor)
# gives 0.729 here: at Zoom the fixed-floor reference no longer transfers to the moving road as it does at Fine.
ZOOM_CALIBRATIONS = {'CAR': 0.670}  # 16 real cars (9 at Cd <= 0.23), Dec 2026; was 0.646 on 5 cars


def calibration_zoom(profile):
    f = ZOOM_CALIBRATIONS.get(profile)
    if f is None:
        return None, "Zoom runs are calibrated for cars only: only the raw drag is shown."
    return float(f), ""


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


def data_root():
    """The add-on's data folder, %LOCALAPPDATA%\\BIRDaero (FluidX3D build, OpenFOAM cases, saved results).
    The folder of earlier versions, SlipstreamAero, is moved there once; if that is not possible (files in use), the
    old folder keeps being used."""
    base = os.environ.get('LOCALAPPDATA') or os.path.join(os.path.expanduser('~'), '.local', 'share')
    new, old = os.path.join(base, 'BIRDaero'), os.path.join(base, 'SlipstreamAero')
    if not os.path.isdir(new) and os.path.isdir(old):
        try:
            os.rename(old, new)
        except OSError:
            return old
    return new


def default_install_dir():
    return os.path.join(data_root(), 'FluidX3D')


def bytes_per_cell(precision='FP16S'):
    """Device memory per cell for D3Q19 + FORCE_FIELD (FluidX3D bytes_per_cell_device)."""
    ddf = 2 if precision in ('FP16S', 'FP16C') else 4
    return 19 * ddf + 17 + 12


# ===================================================================================================== GPU memory
# What the grid may use. Discrete GPUs (Nvidia) report their memory through nvidia-smi. Apple Silicon has unified
# memory: the GPU shares the RAM with macOS and Blender, may use only about 75 % of it, and Apple's OpenCL accepts
# only about a quarter of that in one buffer - FluidX3D's biggest buffer (the 19 distribution functions) must fit
# into it. FluidX3D prints the real numbers of its device at every start; the add-on keeps them in device_info.json
# and plans every later run within them (this also covers AMD and Intel GPUs that nvidia-smi doesn't know).
DEVICE_ROW = re.compile(r'\|\s*(Device Name|Memory, Cache|Buffer Limits)\s*\|\s*(.*?)\s*\|?$')


def device_info_path():
    return os.path.join(data_root(), 'device_info.json')


def load_device_info():
    try:
        with open(device_info_path()) as f:
            d = json.load(f)
        return d if d.get('memory_mb') else None
    except (OSError, ValueError):
        return None


def save_device_info(d):
    try:
        os.makedirs(data_root(), exist_ok=True)
        old = load_device_info() or {}
        if old.get('name') == d.get('name') and old.get('learned') and not d.get('learned'):
            d['max_buffer_mb'], d['learned'] = old['max_buffer_mb'], True  # keep a limit learned from an error
        with open(device_info_path(), 'w') as f:
            json.dump(d, f, indent=1)
    except OSError:
        pass


def _nvidia_mb():
    try:
        out = subprocess.run(['nvidia-smi', '--query-gpu=memory.total', '--format=csv,noheader,nounits'],
                             capture_output=True, text=True, timeout=10,
                             creationflags=0x08000000 if os.name == 'nt' else 0).stdout
        return int(out.split()[0])
    except Exception:
        return 0


def _mac_ram_mb():
    try:
        out = subprocess.run(['sysctl', '-n', 'hw.memsize'], capture_output=True, text=True, timeout=10).stdout
        return int(out.strip()) // 1048576
    except Exception:
        return 0


def detect_memory():
    """dict(name, memory_mb, max_buffer_mb, unified, source) of the GPU FluidX3D will use, or None if unknown.
    Measured values from an earlier FluidX3D start come first; otherwise nvidia-smi, or the RAM of a Mac."""
    d = load_device_info()
    if d:
        d = dict(d)
        d['source'] = 'measured by FluidX3D' + (' (buffer limit learned from an error)' if d.get('learned') else '')
        return d
    mb = _nvidia_mb()
    if mb:
        return dict(name='Nvidia GPU', memory_mb=mb, max_buffer_mb=mb, unified=False, source='nvidia-smi')
    if sys.platform == 'darwin':
        ram = _mac_ram_mb()
        if ram:
            gpu = int(ram * (0.75 if ram >= 36000 else 0.66))  # Apple's GPU working-set limit
            return dict(name='Apple Silicon (unified memory)', memory_mb=gpu, max_buffer_mb=gpu // 4, unified=True,
                        ram_mb=ram, source='estimated from %d GB RAM' % round(ram / 1024.0))
    return None


def memory_budget(d=None, override_mb=0):
    """(budget MB for the whole grid, largest single buffer MB or None). override_mb: the add-on preference."""
    d = detect_memory() if d is None else d
    # Nvidia reports a quarter of its memory as the largest buffer but accepts more (the Fine grid's 3.4 GB buffer
    # runs on an 8 GB RTX 4070), so the reported limit is only used where it is enforced: Apple's unified memory, or
    # once an allocation has actually failed (learned)
    buf = ((d or {}).get('max_buffer_mb') or None) if (d or {}).get('unified') or (d or {}).get('learned') else None
    if override_mb > 0:
        return override_mb, buf
    if not d:
        return 2000, None
    share = 0.6 if d.get('unified') else 0.7  # unified memory: macOS and Blender live in the same RAM
    return int(d['memory_mb'] * share), buf


def max_cells_for_buffer(max_buffer_mb, precision='FP16S'):
    """Most cells whose biggest FluidX3D buffer (19 DDFs per cell) still fits into one allocation (5 % margin)."""
    if not max_buffer_mb:
        return None
    ddf = 2 if precision in ('FP16S', 'FP16C') else 4
    return int(0.95 * max_buffer_mb * 1048576.0 / (19 * ddf))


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


ROAD_STILL_M = 0.08  # m: the road stands still where the body is this close to it (tyre contact patches)
DEFINES_ON = ['D3Q19', 'SRT', 'FORCE_FIELD', 'EQUILIBRIUM_BOUNDARIES', 'MOVING_BOUNDARIES', 'SUBGRID']
DEFINES_OFF = ['D2Q9', 'D3Q15', 'D3Q27', 'TRT', 'BENCHMARK', 'VOLUME_FORCE', 'SURFACE', 'TEMPERATURE', 'PARTICLES',
               'INTERACTIVE_GRAPHICS', 'INTERACTIVE_GRAPHICS_ASCII', 'GRAPHICS']


def patch_defines(text, precision='FP16S'):
    """Switch #define lines in FluidX3D's defines.hpp on/off for the BIRDaero setup."""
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


def install_setup(fx_dir, precision='FP16S'):
    """Put the BIRDaero setup into the checkout and patch defines. Returns a stamp identifying the build."""
    src = os.path.join(fx_dir, 'src')
    setup_cpp = os.path.join(src, 'setup.cpp')
    defines = os.path.join(src, 'defines.hpp')
    for f in (setup_cpp, defines):
        if os.path.exists(f) and not os.path.exists(f + '.orig'):
            shutil.copy2(f, f + '.orig')  # keep the author's originals next to the altered files
    with open(SETUP_TEMPLATE, 'r', encoding='utf-8') as f:
        setup_text = f.read()
    with open(defines + '.orig', 'r', encoding='utf-8') as f:
        defines_text = patch_defines(f.read(), precision)
    defines_text = ("// ALTERED by the BIRDaero Blender add-on: extensions switched for the wind tunnel setup.\n"
                    "// The original file is kept as defines.hpp.orig.\n") + defines_text
    for path, text in ((setup_cpp, setup_text), (defines, defines_text)):
        old = open(path, 'r', encoding='utf-8').read() if os.path.exists(path) else None
        if old != text:
            with open(path, 'w', encoding='utf-8', newline='\n') as f:
                f.write(text)
    return hashlib.sha1((SETUP_VERSION + setup_text + defines_text).encode()).hexdigest()[:16]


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
    """Compile FluidX3D with the BIRDaero setup (skipped if nothing changed). Returns the executable path."""
    stamp = install_setup(fx_dir, precision)
    stamp_file = os.path.join(fx_dir, 'bin', 'birdaero_build.txt')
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
        self.limit = 'budget'
        if max_cells and max_cells < budget_cells:
            budget_cells, self.limit = max_cells, 'buffer'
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
        # moving road: the road stands still only where the body is within this many cells of it (the tyre contact
        # patches). v0.8.0: before, it stood still under the whole footprint, which let a stagnant layer grow under
        # low cars (Octavia, Elroq) and kept their drag drifting for the whole run
        self.road_still = max(3, int(round(ROAD_STILL_M / self.dx)))  # 2 cells blew up at Preview (Cupra, NaN)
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


class NestPlan(Plan):
    """The fine box of a Zoom run: a finer grid around the model inside a coarse Plan.

    lo, hi: the box in coarse tunnel-grid coordinates (flow, up, across); the box stands on the coarse road
    (lo[1] = 0). r: fine cells per coarse cell. Fine tunnel coordinate g_f = a + (g_c - b) * r with b = (lo0, 1, lo2)
    and a = (0, 1, 0), so the road layer (tunnel y 0..1) and the model's ground contact line up in both grids."""

    def __init__(self, coarse, lo, hi, r, precision='FP16S'):
        q = QUALITY['ZOOM']
        self.coarse = coarse
        self.r = float(r)
        self.lo, self.hi = np.asarray(lo, float), np.asarray(hi, float)
        ext = (self.hi - self.lo) * self.r
        self.W, self.H, self.D = (int(np.ceil(e)) for e in ext)  # along, up, across
        self.N = self.W * self.H * self.D
        self.memory_mb = self.N * bytes_per_cell(precision) / 1048576.0
        self.mpu = coarse.mpu
        self.dx = coarse.dx / self.r
        self.cells_per_m = 1.0 / self.dx
        self.L_cells = coarse.L_cells * self.r
        self.Lm, self.Hm, self.Wm = coarse.Lm, coarse.Hm, coarse.Wm
        self.box_m = np.array([self.W, self.H, self.D], float) * self.dx
        self.up_m = coarse.up_m
        self.gap_m = coarse.gap_m
        self.ground = coarse.ground
        self.road_still = max(3, int(round(ROAD_STILL_M / self.dx)))
        self.speed = coarse.speed
        self.re = coarse.re
        self.lbm_u = coarse.lbm_u
        self.lbm_nu = self.lbm_u * self.L_cells / self.re
        self.steps_per_L = self.L_cells / self.lbm_u
        self.avg_start = int(round(q['warm'] * self.steps_per_L))
        self.steps = int(round((q['warm'] + q['avg']) * self.steps_per_L))
        self.report_every = max(10, int(self.steps_per_L / 60))
        self.avg_every = self.report_every * max(1, int(round((self.steps - self.avg_start) / 40.0
                                                              / self.report_every)))
        self.ds = max(1, int(np.ceil((self.N / 16.0e6) ** (1.0 / 3.0))))
        self.blockage = coarse.blockage
        self.reduced = False
        self.limit = 'budget'
        self.b = np.array([self.lo[0], 1.0, self.lo[2]])
        self.a = np.array([0.0, 1.0, 0.0])

    @staticmethod
    def box_for(coarse, gmin, gmax):
        """Fine box (lo, hi in coarse tunnel-grid coordinates) around a model with grid bounds gmin/gmax."""
        Lc, Hc = gmax[0] - gmin[0], gmax[1] - gmin[1]
        zb = ZOOM_BOX
        lo = np.array([gmin[0] - zb['ahead'] * Lc, 0.0, gmin[2] - zb['side'] * Hc])
        hi = np.array([gmax[0] + zb['behind'] * Lc, max(zb['height'] * Hc, gmax[1] + zb['side'] * Hc),
                       gmax[2] + zb['side'] * Hc])
        m = 4.0  # stay a few coarse cells inside the coarse tunnel's own boundaries
        lo = np.maximum(lo, [m, 0.0, m])
        hi = np.minimum(hi, [coarse.W - m, coarse.H - m, coarse.D - m])
        return np.floor(lo), np.ceil(hi)

    @staticmethod
    def ratio_for(coarse, lo, hi, budget_mb, precision='FP16S', max_cells=None):
        """Fine cells per coarse cell: ZOOM cells along the model, or fewer if the box would not fit the budget."""
        r = QUALITY['ZOOM']['cells'] / coarse.L_cells
        n_c = float(np.prod(np.asarray(hi) - np.asarray(lo)))
        cap = budget_mb * 1048576.0 / bytes_per_cell(precision)
        if max_cells:
            cap = min(cap, max_cells)
        r_fit = (cap / n_c) ** (1.0 / 3.0)
        return min(r, r_fit), r_fit < r

    def placement(self, mn, mx):
        s_c, t_c = self.coarse.placement(mn, mx)
        return s_c * self.r, self.a + (t_c - self.b) * self.r

    def nest_lines(self, coarse_field):
        """Case-file lines that tell the solver where the coarse field is and how the grids line up (FX axes)."""
        # fine tunnel coordinate of fine fx cell i (centre): t_f = i + 0.5; coarse t_c = b + (t_f - a) / r;
        # coarse fx index = t_c - 0.5  ->  A + i / r with A = b + (0.5 - a) / r - 0.5  (tunnel axes, then FX order)
        A = self.b + (0.5 - self.a) / self.r - 0.5
        ax, ay, az = A[2], A[0], A[1]  # FX: x across, y flow, z up
        return ["nest_field=" + coarse_field.replace('\\', '/'), "nest_r=%.9g" % self.r,
                "nest_ax=%.9g" % ax, "nest_ay=%.9g" % ay, "nest_az=%.9g" % az]

    def summary(self):
        return ("Zoom: %d x %d x %d = %.1f M cells (%.1f GB), %.1f mm cells, model %d cells long, %d steps; "
                "coarse pass %s" % (self.W, self.H, self.D, self.N / 1e6, self.memory_mb / 1024, self.dx * 1000,
                                    round(self.L_cells), self.steps, self.coarse.summary()))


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
        f.write(b'BIRDaero export for FluidX3D'.ljust(80, b' '))
        f.write(struct.pack('<I', n))
        f.write(rec.tobytes())


def prepare_geometry(G, plan, probes=None, normals=None, close_m=0.01, fill_gain=1.10):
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
    # Openings too big to seal (open wheel arches into an empty engine bay, an unclosed shell): fill the air pockets
    # that have the body on all six sides. Used only when that adds clearly more (> 10 %): closed models gain 0-3 %
    # (wheel-arch pockets) and keep exactly the geometry the calibration was made with.
    filled = voxel.enclosed_fill(mask)
    if filled.sum() > fill_gain * max(float(mask.sum()), 1.0):
        info = dict(info, filled=True, volume_before_fill_m3=float(mask.sum()) * plan.dx ** 3)
        mask = filled
        info['solid_cells'] = int(mask.sum())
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
        k = max(1.0, 0.027 / plan.dx)  # search as far in metres as at Fine (~16 cm), also on Zoom's finer cells
        steps = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0) if k == 1.0 else tuple(
            np.unique(np.round(np.concatenate([[1.0, 1.5, 2.0, 2.5, 3.0], np.linspace(4.0, 6.0 * k, 8)]), 1)))
        for d in steps:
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


def write_case(fx_dir, case_dir, plan, tris_fx, geometry=None, extra=()):
    os.makedirs(case_dir, exist_ok=True)
    for f in ('stop', 'field.bin', 'probes_out.bin', 'forces.csv', 'info.txt', 'solid.bin', 'probe_cells.bin',
              'probes.bin', 'surface_force.bin', 'force_slices.bin'):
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
    lines = ["# written by BIRDaero",
             "dir=" + d, "nx=%d" % plan.D, "ny=%d" % plan.W, "nz=%d" % plan.H,
             "lbm_u=%.9g" % plan.lbm_u, "lbm_nu=%.9g" % plan.lbm_nu,
             "steps=%d" % plan.steps, "avg_start=%d" % plan.avg_start, "avg_every=%d" % plan.avg_every,
             "report_every=%d" % plan.report_every, "ground=%d" % ground, "ds=%d" % plan.ds,
             "road_still=%d" % getattr(plan, 'road_still', 3)] + list(extra)
    os.makedirs(os.path.join(fx_dir, 'bin'), exist_ok=True)
    with open(os.path.join(fx_dir, 'bin', 'birdaero_case.txt'), 'w', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


# ===================================================================================================== running
class Runner:
    """Runs FluidX3D in the background and parses its progress lines."""

    LINE = re.compile(r'BIRDAERO t=(\d+) T=(\d+)')  # FluidX3D wraps long console lines, so match only the start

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
        self.device = {}  # FluidX3D's own report of the GPU: name, memory_mb, max_buffer_mb, unified
        self.memory_error = None  # 'buffer' or 'total' when FluidX3D could not allocate the grid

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
        dm = DEVICE_ROW.search(s)
        if dm and len(self.device) < 4:
            key, val = dm.group(1), dm.group(2)
            if key == 'Device Name' and 'name' not in self.device:
                self.device['name'] = val.strip()
            elif key == 'Memory, Cache':
                m3 = re.match(r'(\d+) MB (V?)RAM', val)
                if m3:
                    self.device.update(memory_mb=int(m3.group(1)), unified=m3.group(2) != 'V')
            elif key == 'Buffer Limits':
                m3 = re.match(r'(\d+) MB global', val)
                if m3:
                    self.device['max_buffer_mb'] = int(m3.group(1))
        if 'accepts a maximum buffer size of' in s:
            self.memory_error = 'buffer'
            m3 = re.search(r'maximum buffer size of (\d+) MB', s)
            if m3:
                self.device.update(max_buffer_mb=int(m3.group(1)), learned=True)
        elif 'does not have enough memory' in s or 'CL_MEM_OBJECT_ALLOCATION_FAILURE' in s or 'error code -4.' in s:
            self.memory_error = 'total'
        if 'BIRDAERO' in s or 'Error' in s or 'error' in s or 'Info' in s or 'Warning' in s:
            self.lines.append(s)
            self.lines = self.lines[-200:]
            self.log(s)
        m = self.LINE.search(s)
        if m:
            self.t, self.T = int(m.group(1)), int(m.group(2))
        elif 'BIRDAERO done' in s:
            self.done = True
            self.stopped = '(stopped)' in s
        elif 'BIRDAERO error' in s:
            self.error = s.split('BIRDAERO error:')[-1].strip()
        elif s.startswith('Error') or 'Error:' in s:
            self.error = s
        elif 'BIRDAERO start' in s:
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
def read_forces(case_dir):
    path = os.path.join(case_dir, 'forces.csv')
    if not os.path.exists(path):
        return np.zeros((0, 4))
    try:
        a = np.loadtxt(path, delimiter=',', skiprows=1, ndmin=2)
    except ValueError:
        a = np.zeros((0, 4))
    return a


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


def read_surface_force(case_dir):
    """Time-averaged force on every surface cell of the body (v0.8.0 setup). Returns (pos, F) in tunnel axes
    [flow, up, across] - pos in full-resolution grid cells (cell centres), F in lattice units (drag = +flow) - or None."""
    path = os.path.join(case_dir, 'surface_force.bin')
    if not os.path.exists(path):
        return None
    with open(path, 'rb') as f:
        magic, n, ns = struct.unpack('<3I', f.read(12))
        if magic != 0x43524653 or n == 0:
            return None
        xyz = np.frombuffer(f.read(n * 6), dtype='<u2').reshape(n, 3).astype(np.float32)
        F = np.frombuffer(f.read(n * 12), dtype='<f4').reshape(n, 3)
    # FX (x across, y flow, z up) -> tunnel (flow, up, across); cell centres, as tunnel_to_fx() maps p -> p - 0.5
    pos = np.stack([xyz[:, 1], xyz[:, 2], xyz[:, 0]], axis=1) + 0.5
    Ft = np.stack([F[:, 1], F[:, 2], F[:, 0]], axis=1).astype(np.float32)
    return pos, Ft


def read_slice_forces(case_dir):
    """Drag per flow slice for every averaging sample: (samples, bins) in lattice units and the bin width (cells)."""
    path = os.path.join(case_dir, 'force_slices.bin')
    if not os.path.exists(path):
        return None, 0
    with open(path, 'rb') as f:
        magic, nb, bw, ns = struct.unpack('<4I', f.read(16))
        if magic != 0x54434C53 or ns == 0:
            return None, 0
        a = np.frombuffer(f.read(nb * ns * 4), dtype='<f4').reshape(ns, nb)
    return a.copy(), int(bw)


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
