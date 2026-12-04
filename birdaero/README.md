# BIRDaero Blender add-on – virtual wind tunnel (v0.9.5)

Formerly "BIRD" (v0.5.5–v0.6.3) and "Slipstream Aero" (up to v0.5.4). From v0.7.0 everything is called BIRDaero:
the add-on and its sidebar tab, the operators and settings, the result objects ("BIRDaero Tunnel", "BIRDaero Plane …"),
the materials and attributes, and the data folder `%LOCALAPPDATA%\BIRDaero`. **Upgrading:** remove the old "BIRD"
extension first (Preferences > Get Extensions), then install BIRDaero. Scenes, results and materials made with
earlier versions are converted automatically when a file is opened, and the old `SlipstreamAero` data folder
(FluidX3D build, saved results) is moved to `BIRDaero` on first start; FluidX3D is rebuilt once.

A virtual wind tunnel inside Blender with three engines:

| Engine | What it is | Use it for |
|---|---|---|
| **FluidX3D (GPU)** – default | [FluidX3D](https://github.com/ProjectPhysX/FluidX3D) by Dr. Moritz Lehmann: GPU lattice Boltzmann LES at the **real Reynolds number**, tens of millions of cells | drag/lift numbers worth comparing, detailed flow |
| **OpenFOAM (accurate, CPU)** – new in v0.5 | [OpenFOAM v2606](https://www.openfoam.com) (openfoam.com, GPL) in WSL2: snappyHexMesh + steady RANS (k-ω SST, wall functions) at full scale | absolute drag **without calibration**, spinning wheels, final numbers |
| **Quick Preview (CPU)** | NumPy port of [Slipstream](https://github.com/cekuhnen/Slipstream) by Claas Kuhnen | flow pictures in seconds, no GPU or compiler needed |

## OpenFOAM engine (v0.5)

### One-time setup (Windows)
1. **WSL2 with Ubuntu:** open PowerShell *as administrator* and run `wsl --install -d Ubuntu-24.04`. Restart if asked,
   then open "Ubuntu" from the Start menu once and create a Linux user name and password.
2. **OpenFOAM v2606** (from openfoam.com), in the Ubuntu window:
   ```
   curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash
   sudo apt-get install -y openfoam2606-default
   ```
3. In Blender choose the engine **OpenFOAM** and press **Check OpenFOAM**. It should report the version, the
   processors and the memory WSL can use.
4. **Memory:** WSL gets half of the PC's memory by default. Standard needs about 12 GB, Fine about 35 GB. To give WSL
   more, create `%UserProfile%\.wslconfig` with
   ```
   [wsl2]
   memory=48GB
   ```
   and run `wsl --shutdown` once.

### What a run does
1. **Geometry:** the selected meshes are taken in real-world size. Interior parts (seats, engine bay, hidden geometry)
   are left out (*Outer Skin Only*), the tyres are found where the model touches the ground (no part names needed) and
   get their own patches, and the frontal area is measured.
2. **Case:** a complete OpenFOAM case is written to `%LOCALAPPDATA%\BIRDaero\openfoam\<model>`:
   tunnel 10 car lengths long (3 in front), blockage about 1.5 %; ground plane 1 cm above the tyre bottoms (contact
   patch); refinement around the car, the underbody and the wake; 2–3 boundary layers.
3. **Run** (inside WSL, in `~/birdaero_openfoam/<model>`): blockMesh → snappyHexMesh → potentialFoam → simpleFoam,
   in parallel on the chosen number of cores. The road moves at the air speed and the tyres turn at road speed
   (rotating wall) when *Spinning Wheels* is on.
4. **Results:** Cd, Cl, Cs averaged over the last 30 % of the iterations; time-averaged pressure on the car's surface
   (vertex colours); velocity and pressure on a grid around the car for streamlines and the slice plane. Logs and the
   raw results are copied back next to the case (`logs`, `postProcessing`).

### Presets
| Quality | Cells (estimate) | Surface cells | Iterations | Typical time on 8 cores |
|---|---|---|---|---|
| Draft | ~3 M | 10–20 mm | 800 | well under an hour |
| Standard | ~8 M | 7.5–15 mm | 1500 | a few hours |
| Fine | ~25 M | 5–10 mm | 2500 | for the 32-core tower |

*Stop* while solving makes OpenFOAM write and finish: you get results from the iterations so far.

### Notes
* Steady RANS gives an average flow; the ± and *Settled* show how much the drag still moves.
* Game and Sketchfab models: a flat underbody or closed grille changes the real drag by much more than the solver
  error, as with the other engines.
* The times above are rough until measured on your machines.

## Requirements for the FluidX3D engine
* A GPU with OpenCL (NVIDIA, AMD or Intel; current driver).
* **Windows:** *Build Tools for Visual Studio* with the *Desktop development with C++* workload (MSVC toolset).
  **Linux:** `g++` and an OpenCL runtime. **macOS:** Xcode command line tools.
* **git** (or download FluidX3D as a zip yourself and point the add-on preferences at the folder).

On the first run the add-on clones FluidX3D into
`%LOCALAPPDATA%\BIRDaero\FluidX3D` (Linux/macOS: `~/.local/share/BIRDaero/FluidX3D`). It then
replaces `src/setup.cpp` with the wind tunnel setup in `fluidx3d/birdaero_setup.cpp` and switches the needed
extensions in `src/defines.hpp` (originals kept as `.orig`). Then it compiles. Later runs reuse that build.

**GPU memory (v0.8.3).** The grid is planned to fit the GPU, so a run doesn't fail for lack of memory:
* **Nvidia:** the memory comes from `nvidia-smi`; the grid may use 70 % of it.
* **Apple Silicon (unified memory):** the GPU shares the RAM with macOS and Blender and may use about 75 % of it.
  Apple's OpenCL also accepts only about a quarter of that in one memory block, and FluidX3D's largest block holds
  19 values per cell. The add-on estimates both from the RAM and gives the grid 60 % of the GPU share; on a 64 GB Mac
  that is ~29 GB, plenty for Fine with any tunnel size. Before v0.8.3 a Mac counted as "GPU memory unknown" and got
  2 GB, so Standard and Fine runs were coarsened.
* **Every GPU:** at each start FluidX3D reports its device's real memory and block limit. The add-on keeps them in
  `device_info.json` and plans later runs within them; this also covers AMD and Intel GPUs.
* **If a run still runs out of memory:** the add-on stores the limit from FluidX3D's error, and the next run fits.
  The preferences show the GPU, its memory and the grid budget. *Measure GPU Again* forgets the stored values, and
  *GPU Memory to Use* overrides the budget.

## Install
Blender 4.2 or newer: *Edit > Preferences > Get Extensions > ⌄ > Install from Disk…* and pick the zip.

## Use
1. Select the mesh(es) to test, or the empty at the top of an imported model (e.g. Sketchfab/FBX): every visible
   mesh below a selected object is included. Triangle soups, interiors and overlapping parts are fine.
2. Sidebar (N) > **BIRDaero**. Set the engine, *Nose Direction* (default −Y), air speed (default 140 km/h) and quality.
   For FluidX3D with Car calibration, tick *Electric car* for an electric car. Unticked, choose the *Combustion*
   type; its amount is added for the radiator airflow and rough underbody that imported models leave out (v0.7.2):
   *Efficient* +0.02 (radiator shutters, covered underbody, often hybrids), *Standard* +0.05, *Sport / off-road*
   +0.08 (large cooling intakes, performance or off-road underbody).
   *Real Length* fills in automatically with the selected model's measured length along the flow (v0.7.2); below it
   the panel shows the measured length, width (mirrors included) and height. If the model is not to scale, type the
   real length: it is remembered for that model (by its collection) and used again whenever you select it. The ruler
   button next to the field puts the measured length back.
3. **Run**. Everything runs in the background. **Stop** ends early and still keeps the results so far.
4. Results go into a **BIRDaero (model name)** collection, one per tested model, so several cars can sit in one
   scene. The *Compare Runs* panel lists every finished run (model, quality, calibrated and raw Cd):
   * **Streamlines**: tubes coloured by speed (`speed` attribute; 1.0 = wind speed).
   * **Slice plane**: speed, pressure or swirl. Move it, then *Update Visuals*. It runs right up to the body: cells
     inside the model take the colour of the nearest air, and the model hides them.
   * **Planes picked on the model** (v0.5.6): in Visuals, press **Y plane**, **Z plane** or **X plane** and click on
     the model; every click adds a plane through that point: Y = cross-section across the flow, Z = horizontal,
     X = lengthwise (for a model whose nose points along Y). While picking, the Y / Z / X buttons or keys switch
     the plane (the active one is highlighted); Esc or right-click ends picking. The planes show the
     region around the model, are coloured like the slice (*Show*: speed, pressure or swirl) and are rebuilt by
     *Update Visuals*; the bin button removes them all. Below the buttons, **Planes** shows or hides all of them at once
     (viewport and render), and the list has an eye, a camera and a ✕ for each plane (v0.5.7). The flow data of the last run is kept on disk
     (`%LOCALAPPDATA%\BIRDaero\results`), so planes can be added after reopening Blender too.
   * **Surface pressure** on your meshes: `BIRDaero Cp` colour attribute and `birdaero_cp` float.
     With *Pressure Material* on (v0.5.2), the model also gets the **BIRDaero Pressure** material, so the colours show
     in Material Preview and in renders (red = high pressure, blue = suction, grey = no reading). It is put on through
     object-level material slots, so your own materials stay untouched: **Original Materials** (or Clear Results)
     brings them back. *Cp min / Cp max* set the colour range.
     A **Color Bar** (v0.5.4) in the bottom right of the 3D view shows which colour is which Cp value, and how many
     pascals Cp = 1 is at the run's speed. It appears while pressure colours are shown and can be turned off.
     Cp is the pressure relative to the free stream, divided by the dynamic pressure ½ρV²: +1 where the air is
     stopped (nose), 0 = free-stream pressure, negative = suction.
     With FluidX3D it is measured at every vertex at full grid resolution.
   * **Numbers**: Cd, Cl, Cs (three decimals, e.g. 0.252; v0.8.1) ± averaging uncertainty, frontal area, drag force and power, lift, and how settled the run is.
     Open *What do these numbers mean?* at the bottom of the Results panel for a one-line explanation of each value
     (v0.3.6).

### For a design team (v0.8.0)
* **Check Model** (main panel, also automatically before every run): flags an implausible size or proportions, parts
  floating away from the body (a tailgate part above the roof), an open door and animated parts (they may sit at a
  frame you don't expect). Each finding has a button that selects the parts.
* **Ride check** (v0.8.2, part of Check Model). It finds the four tyres from the mesh alone: a circle through the
  tread, standing on its lowest point. Then it checks that the front and rear wheels, and the left and right ones,
  touch the ground the same way. Imported models often sit a few millimetres nose-down or nose-up; in the tunnel only
  one axle then touches the road.
  * **Level Car** tilts the whole car, wheels included, about the middle of its four contact points, so all four
    tyres stand on the ground plane (z = 0).
  * The correction sits on a new empty, **BIRDaero Ride (car name)**, and the car is parented to it, so the
    model's own objects stay untouched. **Undo Level** takes it back.
  * Of 29 test cars, four were not level: the Lexus ES (front 7 mm low), Cupra Formentor (9 mm), Škoda Peaq (4 mm)
    and Range Rover L405 (front 2 mm high).
* **Where the Drag Comes From** (FluidX3D): after a run the force on every surface cell is kept.
  * *View*: **Drag Map** colours the car by where it is pushed back (red) or pulled forward (blue);
    **Pressure** is the classic Cp view.
  * The **drag build-up curve** in the 3D view shows how the drag adds up from nose to tail; steep steps are where it
    comes from.
  * **Hot spots**: numbered markers on the five areas with the most drag.
  * **Drag by area**: front, upper body, mirrors, wheels and arches, underbody, rear, each with its share. A ▲ marks
    an area well above what is typical for a car.
  * **Suggestions**: what usually helps for each marked area (air curtains, wheel design, a diffuser, a longer roof
    spoiler …). They are hints from experience, not a guarantee, so test them.
  * **Not converged**: a warning, and where along the car the drag was still changing.
* **Variant Compare**: put each design in its own collection at the same place (A = baseline, B = change) and press
  Compare. Both run on exactly the same grid, so voxel noise does not blur the difference. The panel gives:
  * the difference in drag counts (1 count = 0.001 Cd) ± 2 standard errors, and a verdict;
  * Δ Cd·A and the power and energy at 130 km/h;
  * which areas changed, and both build-up curves in the 3D view.

  The difference is taken from the raw drag, because the calibration that makes the absolute Cd right squeezes the
  differences between shapes about 2×.

Quality presets (FluidX3D) are defined by **grid cells along the model**, so every computer computes the same grid
and gets the same numbers; a faster GPU just finishes sooner:

| Preset | Cells along the model | Air run (model lengths) | Taycan: RTX 4070 Laptop | RTX 3500 Ada Laptop | RTX 6000 Ada |
|---|---|---|---|---|---|
| Preview | 90 | 3 + 2 | ~0.5 min | ~0.3 min | ~0.1 min |
| Standard | 145 | 4 + 4 | ~4 min | ~2.5 min | ~1 min |
| Fine | 180 | 4 + 6 | ~12 min | ~7 min | ~3 min |
| Max | all GPU memory | 4 + 6 | 182 cells, ~13 min | 208 cells, ~13 min | 331 cells, ~37 min |
| **Fine Zoom** (v0.9.0, experimental) | 145 in the tunnel, then **360** in a box around the car | 4 + 4, then 2 + 4 | ~20–27 min (measured, cars) | | |

Times are estimated from GPU memory bandwidth and don't include setup. *Max* gives the most detail on big GPUs,
but the calibration was only measured up to Fine, so the panel flags its calibrated value as less certain. If a
preset doesn't fit the GPU memory budget (very large or wide models on small GPUs), it's coarsened automatically
and the panel says so. The budget is set in the add-on preferences (default: 70% of GPU memory).

### Fine Zoom (v0.9.0, experimental)
FluidX3D uses one cell size for the whole tunnel; it has no grid refinement. In the Standard tunnel the car and its
near wake are only about 3 % of the box, yet they get the same cells as the empty air around them. *Fine Zoom*
puts the cells where the car is, as a **nested run** in two passes:
1. **Coarse pass:** the whole tunnel on the Standard grid (145 cells along the car).
2. **Zoom pass:** a box around the car with ~2.5× finer cells (360 along the car, 13 mm on a 4.7 m car).
   * Size of the box: 0.5 car lengths ahead, 1.5 behind, 2.1 car heights high, 0.6 car heights to each side.
   * Faces: the inflow, top and sides take the coarse pass's time-averaged flow. The outlet keeps the coarse
     pressure but lets the wake leave freely (zero-gradient velocity).
   * The air inside starts from the coarse flow, so the zoom pass needs only 2 car lengths of warm-up.

On an 8 GB laptop GPU the zoom box is ~75 M cells (4.6 GB), the same memory as Fine, for ~1.6–2× its time. If the
box doesn't fit the GPU, it gets fewer cells and the panel says so. The note under the result also gives the coarse
pass's raw Cd.

**Validation (30 Nov 2026).**
* *Calibration:* Car calibration factor 0.646 ± 0.032, fitted on five real cars with published Cd on the moving road
  (Octavia, Octavia Combi, Kona Electric, Polestar 3, Ioniq 6). Their average error is 3.8 %, as good as Fine on the
  same cars (3.7 %). Fixed floor and Bluff calibration aren't measured for Zoom.
* *DrivAerML on a fixed floor* asks for 0.729 at Zoom: the fixed-floor reference no longer carries over to the
  moving road as it does at Fine.
* *What Zoom adds is resolution for small changes:*

| | Octavia (liftback) | Octavia Combi (estate) | Difference |
|---|---|---|---|
| Škoda | 0.24 | 0.26 | +0.020 (+8 %) |
| Fine, raw Cd, same grid (Variant Compare) | 0.4315 | 0.4316 | 0.000: not resolved |
| Fine Zoom, raw Cd, separate runs | 0.3366 | 0.3548 | +0.018 (+5.4 %) |
| Fine Zoom, Variant Compare (same grid) | 0.3371 | 0.3561 | **+0.019 ± 0.006 (+5.6 %)** |

* *Raw differences:* on the same grid Zoom finds +0.019 ± 0.006 against Škoda's +0.020, which supports reporting raw
  differences in Variant Compare. Its breakdown by area fits the shape change: the estate's longer roof carries
  less drag on the upper body (−18 counts raw), and its blunter tail more at the rear (+32).
* *Not settled at Fine:* the Kona reads 8 % high at Zoom (2 % at Fine). Finer cells also show more of a game model's
  gaps and missing details, so absolute values on a single car scatter as much as at Fine.
* *Pressure colours:* surface probes are searched as far in metres as at Fine, so the colours still cover most of the
  car (85–92 % of the vertices).

## How the FluidX3D run is set up
* **Voxelization is done by the add-on, not by FluidX3D.** It marks every cell the surface touches (at 2× resolution),
  floods the outside air from the box borders, and treats everything the air can't reach as solid. Downloaded models
  (triangle soups, overlapping panels, interiors, unwelded STL imports) work without repair. FluidX3D's own
  ray-parity voxelizer needs watertight meshes and failed on a real car model.
* **Forces are read on odd time steps only.** With FluidX3D's in-place streaming, the force field read on even steps
  was badly scattered in testing (Cd 0.44 ± 3.7 vs 0.51 ± 0.08 on odd steps, same flow).
* **Moving road:** the floor moves at wind speed except at the tyre contact patches (where the body is within 8 cm of
  it, at least 3 cells: 2 cells made a Preview run unstable), where it is held still: a rigid model can't roll its wheels, and road sliding right under a still tyre made the
  run unstable. Up to v0.7.2 the road was held still under the model's whole footprint; under low cars a stagnant
  layer then grew under the front and the drag never settled (Octavia, Elroq).
* **Leaky meshes are sealed automatically.** Imported game or Sketchfab models often have panel gaps. The outside
  air then floods the cabin, and the body comes out hollow (a Lexus ES model: 2.95 m³ instead of 8.3 m³). The add-on
  also voxelizes with a ~1 cm morphological closing and uses that only when it is clearly bigger, so watertight
  models keep exactly the geometry the calibration was measured with. The panel note says when this happened.
* **Large openings are filled too** (v0.6.0). Some models have openings far too big to seal, for example open wheel
  arches into an empty engine bay: a Range Rover Velar model came out with a hollow front and rear (6.8 m³ instead of
  9.8 m³) and read 9-19 % low. Air pockets with the body on all six sides (up, down, front, back, left, right) are
  then filled. This is used only when it adds more than 10 %: the closed models gain 0-3 % (wheel-arch pockets) and
  keep their exact geometry, so the calibration still holds. The panel note says when this happened.
* Surface pressure is measured at every mesh vertex: in the first air cell next to it, searched on both sides
  because downloaded meshes often have flipped normals.

## Accuracy
* **FluidX3D engine**: LES at the real Reynolds number, but without a wall model. In FluidX3D's own Ahmed body
  example the author notes drag comes out 1.3–2× too high. Cells near the ground and around fine details limit
  accuracy too. Compare design changes at identical settings, and check your setup once against a model with
  published data (e.g. the DrivAer car or the Ahmed body).
* Tests on an RTX 4070 Laptop GPU (Nov 2026):
  * Sphere at Re 19,000, free air, Preview: Cd 0.58 (textbook 0.40–0.47).
  * Porsche Taycan at 100 km/h, Preview (91 cells long, about 35 s each): Cd 0.58 in free air, 0.65 on a fixed
    floor, 0.55 on the moving road (Porsche publishes 0.22).
  * Grid refinement, Taycan on the moving road: Preview 0.553, Standard (44.5 M cells) 0.480, Fine (89.5 M cells,
    182 cells long) 0.442 ± 0.004. Extrapolated to an infinitely fine grid (first order): about 0.34, or about 1.5×
    the published value. That remaining gap is the no-wall-model bias.
  * Expect numbers to drop as the grid gets finer. They are for comparing designs, not for quoting.
* **Calibrated Cd (v0.3).** The Results panel shows raw drag and drag scaled by a reference test at the same
  quality. Pick the profile under *Calibration*:
  * **Car (DrivAer)** (default): the open DrivAerML dataset, run 1. It is a realistic car with wheels, mirrors and
    a detailed underbody, tested with static wheels, a fixed floor and 140 km/h. The reference is its high-fidelity
    CFD, Cd·A = 0.675 m²; that CFD reads ~7% above the wind tunnel on the DrivAer baseline. The raw bias was steady at
    1.85–1.91× on all grids.
  * **Bluff body (Ahmed)**: Ahmed body, 25° slant, wind-tunnel Cd ≈ 0.29. The raw bias was 2.5–2.9×.
  * **None**: raw values only.

  | Quality | DrivAer raw Cd·A | Car factor | Ahmed raw Cd | Bluff factor | Taycan raw | Taycan, car-calibrated (Porsche 0.22) |
  |---|---|---|---|---|---|---|
  | Preview | 1.246 | 0.542 | 0.834 | 0.350 | 0.553 | 0.299 |
  | Standard | 1.289 | 0.523 | 0.768 | 0.380 | 0.480 | 0.251 |
  | Fine | 1.257 | 0.537 | 0.735 | 0.397 | 0.442 | **0.237 (+8%)** |

  The factor is interpolated for the actual cells along the model in each run. v0.6.3–v0.7.0 multiplied the Car
  factors by 0.95 (Fine: 0.510); v0.7.1 uses them unchanged again (Fine: 0.537), see Real cars.
  Use Standard or Fine for numbers. Preview is too coarse for small gaps and details, so it's for pictures only. The
  bias depends on the body type: the Ahmed body needs a much stronger correction than a car, so choose the matching
  profile. Lift and pressure colours are not calibrated. Neither FP16C storage nor a lower lattice speed (0.05) changed
  the raw results: the bias comes from the grid resolution and the missing wall model.
* **Real cars, rerun with v0.9.1 (30 Nov – 1 Dec 2026).** All 27 test cars with a published value, Fine, 140 km/h,
  moving road with the v0.8.0 road fix; table in the repository README. Average error 6.2 % (G63 aside), no
  overall bias (+1.5 %). Above published Cd 0.23 (21 cars): 4.4 %, worst 10 %. At 0.23 or below (Taycan, Ioniq 6,
  Avatr 12, Denza Z9 GT, Maextro S800): all read high, +14 % (+0.03 Cd) on average. A refit (electric scale
  0.978 ± 0.020, Efficient +0.023, Sport +0.092, Standard +0.08 from one review value) would only take the error from
  6.2 % to 5.8 % and no change exceeds about one standard error, so the constants stay. The G63 reads 0.39 against
  0.55. The batch log and results are in `Documents\Slipstream\validation\recal_v091`.
* **v0.9.5 changes:** suggestions compare each area with the other cars run at the same quality (Fine Zoom front end is about 56 %, not the literature 15 %), mark only clear outliers, size them in counts and say where on the car; without an outlier the biggest hot spots are shown. *Update Comparison Data* for older runs. Real Length errors no longer collapse the areas. Taycan 0.209 and Ioniq 6 0.223 at Fine Zoom.
* **v0.9.4 changes:** Results Library: every run kept (numbers, settings, car, flow field); click a run to show its
  car, numbers and visuals; ◀ ▶ step through runs; *Find Kept Runs*. Fine Zoom factor 0.670 from 16 cars (slippery cars:
  Fine +15 % high, Fine Zoom 5.9 %); the Results panel suggests Fine Zoom below Cd ~0.255. Results in
  `Documents\Slipstream\validation\slippery_v093`.
* **v0.9.3 changes:** speed in big files: one object/collection index replaces Blender's slow `children` and
  `users_collection` lookups; the selected model and its size are cached (the nose direction only swaps axes). G-Class
  in a 10,700-object file: selection 2.6 s → 0.02 s, Check Model 12.9 s → 1.1 s, same results.
* **v0.9.2 changes:** during a run only the sidebar is redrawn (whole-view redraws in Material Preview with earlier
  results showing took GPU time from the solver: 13 → ~50 min per car); the streamline tube radius applies with one
  update.
* **Real cars (v0.7.2, old road; kept for reference).** 27 Sketchfab/game models, Fine (162–180 cells long on the
  8 GB GPU), moving road, Car calibration, 140 km/h (the first four at 100 km/h; Cd was the same at both speeds on
  the ID.4). The models with door animations were checked and rerun; four with wrong animations were removed.

  | Model | Electric car / Combustion type | Raw Cd | Calibrated Cd | Published | Error |
  |---|---|---|---|---|---|
  | Porsche Taycan | ✓ | 0.449 | 0.241 | 0.22 | +10 % |
  | Zeekr 7X 2025 | ✓ | 0.496 | 0.265 | 0.247 | +7 % |
  | VW ID.4 2021 | ✓ | 0.499 | 0.265 | 0.28 | −5 % |
  | Hyundai Kona Electric 2024 | ✓ | 0.508 | 0.270 | 0.27 | 0 % |
  | Hyundai Ioniq 6 2025 | ✓ | 0.420 | 0.226 | 0.21 | +7 % |
  | Škoda Elroq 2025 | ✓ | 0.517 | 0.275 | 0.26 (0.261–0.281) | +6 % |
  | Polestar 4 2026 | ✓ | 0.457 | 0.245 | 0.269 | −9 % |
  | Polestar 3 2027 | ✓ | 0.527 | 0.282 | 0.29 | −3 % |
  | Polestar 2 2020 | ✓ | 0.475 | 0.255 | 0.278 | −8 % |
  | Geely E2 2026 | ✓ | 0.529 | 0.281 | 0.29 (evkx, not Geely) | −3 % |
  | Lexus ES 300h | – Efficient (+0.02) | 0.422 | 0.246 | 0.26 | −5 % |
  | Škoda Octavia 2024 | – Efficient (+0.02) | 0.421 | 0.246 | 0.24 (from) | +3 % |
  | Škoda Octavia Combi 2024 | – Efficient (+0.02) | 0.434 | 0.253 | 0.26 (from) | −3 % |
  | Škoda Kodiaq 2024 | – Efficient (+0.02) | 0.477 | 0.275 | 0.282 (0.281–0.309) | −3 % |
  | VW Arteon 2022 | – Efficient (+0.02) | 0.418 | 0.244 | 0.265 | −8 % |
  | AITO M9 2026 (EREV) | – Efficient (+0.02) | 0.492 | 0.283 | 0.26 | +9 % |
  | Cupra Formentor 2021 | – Standard (+0.05) | 0.477 | 0.305 | 0.33 (review, not Cupra) | −8 % |
  | Range Rover Velar 2018 | – Sport (+0.08) | 0.494 | 0.344 | 0.32 (best) – 0.36 (V6) | +1 % |
  | Range Rover L405 | – Sport (+0.08) | 0.513 | 0.354 | 0.34 – 0.35 | +3 % |
  | BMW M4 G82 2021 | – Sport (+0.08) | 0.439 | 0.315 | 0.34 | −7 % |
  | Mercedes-AMG G63 2020 | – Sport (+0.08) | 0.563 | 0.379 | 0.55 | −31 % |
  | Hyundai Ioniq 9 2026 | ✓ | 0.558 | 0.298 | 0.269 (rear-left door open in the model) | – |
  | Lucid Air Sapphire 2024 | ✓ | 0.457 | 0.245 | 0.197 (Lucid Air; Sapphire not published) | – |
  | Honda Civic RS 2024 | – Standard (+0.05) | 0.451 | 0.292 | not published | – |
  | Honda Prelude 2026 | – Efficient (+0.02) | 0.454 | 0.263 | not published | – |
  | Honda Vezel RS (HR-V) | – Efficient (+0.02) | 0.509 | 0.291 | not published | – |
  | Geely Monjaro EM-i 2026 | – Efficient (+0.02) | 0.498 | 0.286 | not published | – |

  21 cars with a published value: average error 6.6 %, worst 31 % (G63); without the G63, 5.4 %, worst 10 %.
  * **Electric cars** (10): published / calibrated = 1.003 ± 0.069 of DrivAerML run 1's factor, so the Car factor
    stays unscaled (v0.7.1).
  * **Combustion cars:** Efficient cars needed +0.023 (6 cars), the Range Rovers and BMW M4 +0.084, the Formentor
    +0.075. The types stay +0.02 / +0.05 / +0.08. The Arteon (−8 %), AITO M9 (+9 %) and Geely E2 (−3 %) were run
    after the types were set (an out-of-sample check).
  * **G63:** published 0.55, BIRDaero 0.38 (raw 0.563 vs 0.49–0.51 for the Range Rovers). Brick-shaped off-roaders
    come out far too low; no setting corrects this yet.
  * **Model problems found:** the Ioniq 9 model has its rear-left door about 24 cm open (excluded); the Polestar 4
    model had two tailgate parts floating 0.8 m above the roof (run without them). The Lucid Air Sapphire has no
    published figure (the Air's 0.197 is for other wheels and without the Sapphire's aero parts); the Civic RS,
    Prelude, Vezel RS and Monjaro EM-i have none either; the Ioniq 5 N is being reimported. These are not in the
    averages.
  * Published figures are the makers' best case (smallest wheels, closed shutters); some models have bigger wheels
    or other mirrors than that version. The Formentor's 0.33 comes from a review and the Geely E2's 0.29 from evkx,
    not from the makers.
* **Reference shapes (v0.6.3 check).** Five DrivAerML variants across the dataset's drag range (Cd 0.237–0.340,
  fixed floor, 140 km/h, Fine 180 cells): factor 0.507 ± 0.039, rising with drag (0.449 … 0.548); run 1, used for
  the original calibration, is one of the draggiest (0.537), so v0.6.3 lowered the Car calibration by 5 % (factor
  ×0.95); the 22 real cars of v0.7.1 put it back to 1.0. Three SHIFT-SUV estate variants (quarter scale, 50 m/s):
  0.596 ± 0.017 on the moving road, 0.535 on a fixed
  floor: the moving road lowers raw drag by ~8 %, and with the same floor SUV and sedan agree within the scatter.
  Calibrated differences between close variants are about half the real ones (a raw-Cd difference maps about 1:1,
  slope 0.97 ± 0.21), and differences under ~5 % are not resolved. The ranking between close cars is not reliable.
* **CPU preview**: scaled-down Reynolds number. Car-like shapes read 2–3× (or more) too high. Use it for pictures.

## Licences
* **OpenFOAM** (openfoam.com) is free software under the GNU GPL v3. It is not bundled or modified: you install it in
  WSL yourself, and the add-on only writes input files for it and reads its output.
* BIRDaero add-on code: MIT (see LICENSE). The CPU solver is a port of Slipstream (MIT, Claas Kuhnen).
* **FluidX3D is not included.** It is downloaded from its official repository and used under its own licence:
  free for public research, education and personal use; **no commercial and no military use**; altered versions
  must be marked as such. The setup file this add-on installs is marked as an altered file. See FluidX3D's
  LICENSE.md, and cite its references if you publish results.
