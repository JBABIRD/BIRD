# BIRDaero Blender add-on – a virtual wind tunnel for Blender

A virtual wind tunnel inside Blender: select a car (or any model), press **Run**, and get drag and lift
coefficients, streamlines, a pressure-coloured surface and a velocity slice plane, all as Blender objects.

![Surface pressure on four car models, FluidX3D engine](docs/images/four_cars_pressure.jpg)

It started as a Blender port of [cekuhnen/Slipstream](https://github.com/cekuhnen/Slipstream), a browser wind
tunnel, and grew into an add-on with three engines:

| Engine | What it is | Status |
|---|---|---|
| **FluidX3D (GPU)** | [FluidX3D](https://github.com/ProjectPhysX/FluidX3D) lattice Boltzmann LES on the graphics card, at the real Reynolds number, calibrated on the DrivAerML reference car | **Validated** (see below) |
| **OpenFOAM (CPU)** | [OpenFOAM v2606](https://www.openfoam.com) in WSL2: snappyHexMesh + steady RANS (k-ω SST), no calibration needed | **Experimental**: the pipeline runs end to end, but no validated result yet |
| **Quick Preview (CPU)** | NumPy port of the original Slipstream solver | Pictures only |

Neither FluidX3D nor OpenFOAM is included: the add-on downloads and builds FluidX3D on first use, and OpenFOAM is
installed by the user in WSL2 (steps in the add-on README).

## Validation (FluidX3D engine, Fine quality)

**Real cars** (game/Sketchfab models, rerun on 30 Nov – 1 Dec 2026 with v0.9.1: Fine, 140 km/h, moving road with
the v0.8.0 road fix, Car calibration unchanged since v0.7.2), against the manufacturers' published values:

| Model | Electric car / Combustion type | Raw Cd | BIRDaero Cd | Published | Error |
|---|---|---|---|---|---|
| Porsche Taycan | ✓ | 0.493 | 0.265 | 0.22 | +20 % |
| Zeekr 7X 2025 | ✓ | 0.481 | 0.257 | 0.247 | +4 % |
| VW ID.4 2021 | ✓ | 0.497 | 0.265 | 0.28 | −5 % |
| Hyundai Kona Electric 2024 | ✓ | 0.511 | 0.272 | 0.27 | +1 % |
| Hyundai Ioniq 6 2025 | ✓ | 0.450 | 0.242 | 0.21 | +15 % |
| Hyundai Ioniq 9 2026 | ✓ | 0.490 | 0.262 | 0.269 | −3 % |
| Polestar 4 2026 | ✓ | 0.465 | 0.249 | 0.269 | −7 % |
| Polestar 3 2027 | ✓ | 0.524 | 0.281 | 0.29 | −3 % |
| Polestar 2 2020 | ✓ | 0.465 | 0.250 | 0.278 | −10 % |
| Škoda Peaq 2026 | ✓ | 0.489 | 0.262 | 0.249 | +5 % |
| VW ID.3 2024 | ✓ | 0.483 | 0.256 | 0.263 | −3 % |
| Avatr 12 | ✓ | 0.451 | 0.242 | 0.217 (low-drag wheels; 0.233 sport wheels) | +12 % |
| Denza Z9 GT | ✓ | 0.491 | 0.264 | 0.23 (evkx) | +15 % |
| Škoda Elroq 2025 | ✓ | 0.473 | 0.252 | 0.26 | −3 % |
| Maextro S800 2025 | ✓ | 0.434 | 0.233 | 0.219 | +6 % |
| Avatr 07 | ✓ | 0.507 | 0.271 | 0.259 | +5 % |
| Lexus ES 300h (levelled) | – Efficient (+0.02) | 0.436 | 0.254 | 0.26 | −2 % |
| Škoda Octavia Combi 2024 | – Efficient (+0.02) | 0.439 | 0.256 | 0.26 (from) | −2 % |
| Škoda Octavia 2024 | – Efficient (+0.02) | 0.432 | 0.252 | 0.24 (from) | +5 % |
| Škoda Kodiaq 2024 | – Efficient (+0.02) | 0.500 | 0.287 | 0.282 (0.281–0.309) | +2 % |
| VW Arteon 2022 | – Efficient (+0.02) | 0.424 | 0.248 | 0.265 | −6 % |
| AITO M9 2026 (EREV) | – Efficient (+0.02) | 0.490 | 0.282 | 0.26 | +8 % |
| Cupra Formentor 2021 (levelled) | – Standard (+0.05) | 0.478 | 0.305 | 0.33 (review, not Cupra) | −8 % |
| Range Rover Velar 2018 | – Sport (+0.08) | 0.487 | 0.340 | 0.32 (best) – 0.36 (V6) | 0 % |
| Range Rover L405 | – Sport (+0.08) | 0.517 | 0.356 | 0.34 – 0.35 | +3 % |
| BMW M4 G82 2021 | – Sport (+0.08) | 0.431 | 0.312 | 0.34 | −8 % |
| Mercedes-AMG G63 2020 | – Sport (+0.08) | 0.576 | 0.386 | 0.55 | −30 % |
| Lucid Air Sapphire 2024 | ✓ | 0.420 | 0.226 | 0.197 (Lucid Air; Sapphire not published) | – |
| Hyundai Ioniq 5 N 2025 | ✓ | 0.498 | 0.265 | not published | – |

26 cars with a published value (G63 aside): **average error 6.2 %**, no overall bias (+1.5 %). The error depends
on how slippery the car is:

* **Published Cd above 0.23** (21 cars, electric and combustion): average error **4.4 %**, worst 10 % (Polestar 2),
  bias −1.3 %.
* **Published Cd 0.23 or lower** (Taycan, Ioniq 6, Avatr 12, Denza Z9 GT, Maextro S800): every one reads high, by
  +14 % on average (+0.03 Cd), the Taycan by 20 %. Treat a result around 0.25 as "0.22–0.25". These cars came out
  about 0.02 high with the old road (v0.7.2); the road fix raised the low cars' drag more than the others' (Taycan
  raw +9 %, the Octavia Combi +1 %).

**Recalibration checked, constants unchanged.** A refit on the 26 cars gives an electric scale of 0.978 ± 0.020
(1.0 now), Efficient +0.023 (now 0.02), Sport +0.092 on three cars (now 0.08) and Standard +0.08 from a single car
whose value comes from a review. It would lower the average error only from 6.2 % to 5.8 %, and no change is
larger than about one standard error, so the v0.7.2 calibration stays. A slope as well as a scale does not help
either (6.8 %): the scatter is model by model, not a trend in the calibration. Game models have a closed front and
a smooth floor: right for an electric car, but a combustion car also has radiator airflow and an exhaust,
suspension and tank under the floor, so the add-on asks for the *Combustion* type: **Efficient** +0.02 (radiator
shutters, covered underbody: Octavia, Kodiaq, Arteon, Lexus ES, AITO M9), **Standard** +0.05 and **Sport /
off-road** +0.08 (BMW M4, Range Rovers). Every car sat level on its wheels in the ride check (within 1 mm). Not
rerun because the models are no longer in the test file: Geely E2 (0.281 vs 0.29 with v0.7.2), Honda Civic RS,
Prelude and Vezel RS, Geely Monjaro EM-i (none published).

**Moving road fix (v0.8.0).** Up to v0.7.2 the road stood still under the car's whole footprint. Under low cars a
stagnant layer then grew under the front for the whole run, and the drag never settled: the Octavia drifted by 84 %
during averaging and the Elroq by more than 30 %. Now the road stands still only at the tyre contact patches (where
the body is within 8 cm of it). The Octavia settles (6 %) and the Elroq too (4 %). Cars that had settled before
change by about 1 % (Octavia Combi 0.4336 → 0.4388 raw), so the calibration is unchanged. BIRDaero now warns when a
run has not settled (more than 10 % drift).

**Limit: brick-shaped off-roaders.** The Mercedes-AMG G63 (published 0.55) comes out at 0.39, 30 % low: BIRDaero sees
far less difference between a box and a streamlined car than there really is. Treat results for G-Class, Defender or
Wrangler-type shapes as too low.

**Check the model first.** Imported models with door animations can sit with a door open or a tailgate part floating
(the Ioniq 9 model once had its rear-left door ~24 cm open, the Polestar 4 model two tailgate parts 0.8 m above the
roof). v0.8.0 checks this before every run (*Check Model*): implausible size or proportions, floating parts, an open
door and animated parts, each with a button that selects the parts.

**Reference shapes with exactly known drag** (high-fidelity CFD of the same geometry, so the model's missing details
play no part), November 2026:

* **DrivAerML** (notchback sedan, hybrid RANS-LES, 140 km/h, fixed floor): five variants spanning the dataset's whole
  drag range (Cd 0.237–0.340). Calibration factor 0.507 ± 0.039; the factor rises with drag (0.449 for the lowest,
  0.548 for the highest). v0.6.3 therefore lowered the Car calibration by 5 %; with 22 real cars, v0.7.1 went back to
  run 1's factor (0.537 at Fine).
* **SHIFT-SUV** (Luminary, AeroSUV estate at quarter scale, DES, 50 m/s): three variants. On BIRDaero's moving road the
  factor is 0.596 ± 0.017; on a fixed floor like DrivAerML 0.535. The moving road lowers BIRDaero's raw drag by ~8 %;
  with the same floor, the SUV and the sedans agree within the scatter, so no separate body-style setting is needed.
* **DrivAerNet++** (8,121 designs): fastbacks with a detailed underbody average Cd 0.273, with a smooth underbody
  0.242–0.246. A rough underbody is worth about +0.03; the rest of the combustion correction is radiator airflow, which is
  small with radiator shutters (Efficient) and large on sport and off-road cars.

**Comparing variants:** BIRDaero ranks clearly different shapes correctly, but the calibrated difference between two
variants is only about half the real one (the raw-Cd difference is the better estimate, so *Variant Compare* reports
that), and differences under ~5 % (the SHIFT-SUV variants) are below what it can resolve at Fine. On its own grid the
Octavia Combi read 0.4388 raw; on the same grid as the Octavia it read 0.4316. Placing the car on the grid alone
moves the result by ~1.5 %, which is why *Variant Compare* locks the grid. The two came out identical there
(0.4315 vs 0.4316, ± 0.002), although Škoda quotes 0.24 vs 0.26. The estate traded less drag on the roof for more at
the tail, but the totals did not move: a small rear change like this is below BIRDaero's resolution.

### New in v0.8.0
* **Check Model** before every run: size and proportions, floating parts, open doors, animated parts.
* **Where the Drag Comes From**: drag map on the car, build-up curve, hot spots, drag by area against the other cars at the same quality,
  and suggestions for the areas well above typical.
* **Variant Compare**: two designs on exactly the same grid; difference in counts ± uncertainty, Δ Cd·A, kW and
  kWh/100 km at 130 km/h, and which areas changed.
* **Moving road fix** and a **not converged** warning (see above).
* **Fine Zoom** (v0.9.0, experimental): a nested run. A coarse pass covers the whole tunnel (Standard grid), then
  a box around the car runs with 360 cells along it (2× Fine), fed by the coarse pass's flow. It needs the same GPU
  memory as Fine and ~1.6–2× its time.
  * Calibrated first on five real cars (factor 0.646), then on 16 (v0.9.4, factor **0.670** ± 0.014): nine slippery
    cars published at Cd 0.23 or lower and seven normal ones. **Use it for low-drag cars:**

    | Cars | Fine | Fine Zoom (0.670) |
    |---|---|---|
    | 9 slippery (Taycan, Ioniq 6, SU7 Max, BYD Seal, CLA EV, Model S Plaid, Avatr 12, Denza Z9 GT, Maextro S800) | 15.3 % (all high, +15 %) | 5.9 % (bias +0.5 %) |
    | 7 normal (ID.4, Kodiaq, Polestar 2 and 3, Kona, Octavia, Octavia Combi) | 4.0 % | 6.6 % |

    Fine Zoom also follows the published values more closely overall (correlation 0.81 against 0.67 at Fine).
    The SU7 Max stays high (+20 %), the Polestar 2 low (−14 %). The EQS 580 model reads 0.202 against Mercedes' 0.20,
    which is for the lowered car on 19-inch AMG wheels; it is left out of the fit. Below about 0.255 at Fine the
    Results panel now suggests Fine Zoom.
  * It resolves the Octavia liftback vs estate difference that Fine couldn't: on the same grid +0.019 ± 0.006 raw
    against Škoda's +0.020.
* **Apple Silicon and other GPUs** (v0.8.3): the grid is planned within the real GPU memory and largest memory
  block. Unified memory on Macs is detected (before, a Mac got a 2 GB budget). FluidX3D's own device report is
  stored, and a limit learned from an out-of-memory error is kept, so the next run fits. An unstable run (NaN) is now
  reported as an error instead of giving numbers.
* **Ride check and Level Car** (v0.8.2): finds the four tyres and checks that they touch the ground the same way.
  Level Car tilts the car, wheels included, onto the ground plane through a "BIRDaero Ride" empty. Of 29 test cars,
  four sat 2–9 mm nose-down or nose-up. Levelled, the Lexus ES read 0.254 (was 0.246, published 0.26; the road fix is
  included in that change). The Cupra Formentor did not change (0.305).
* **v0.9.2:** all 27 test cars rerun with the current road and the calibration checked (unchanged; see Validation).
  During a run the add-on now redraws only the sidebar: redrawing the whole 3D view every 0.4 s took GPU time from
  the solver when the view was in Material Preview with earlier results showing (a batch slowed from 13 to about
  50 minutes per car). Changing the streamline tube radius now applies with one update instead of two.
* **v0.9.3:** much faster in big files. Blender's own `Object.children` and `Object.users_collection` look through
  every object in the file on each call; in the 10,700-object test file that made selecting a car, changing the nose
  direction, Check Model and Level Car take seconds. The add-on now builds one index per moment instead. Measured on
  the G-Class (707 parts): finding the selected model 2.6 s → 0.02 s, model size 2.5 s → 0.04 s (changing the nose
  direction now reuses it), panel redraw several seconds → 0.04 s, Check Model 12.9 s → 1.1 s with identical results.
  The ride check's duplicate-point removal is about six times faster.
* **v0.9.5: suggestions that fit the car** ("Where the Drag Comes From"). The fixed "typical" shares were wrong for
  BIRDaero's own solver modes (Fine puts about 45 % of the drag on the front end, Fine Zoom about 56 %), so every Fine Zoom
  car got the same two hints. Each area is now compared with the **other cars run at the same quality** (the median of the
  kept runs, one per car; the 13 Fine Zoom and 5 Fine cars of the 4 Dec 2026 library are built in until you have four
  of your own). An area is marked ▲ and gets hints only when it is clearly above them (at least two spreads and
  three points), with its size in counts (0.001 Cd) and the worst place on the car (height, side, distance from the nose
  or tail). When no area stands out, the two biggest hot spots are shown instead, labelled lower confidence. New runs keep
  their drag areas in the run file; *Update Comparison Data* reads them from runs kept before v0.9.5 (once). A wrong Real
  Length (e.g. 1.3 m for a car) no longer collapses all areas into "Wheels". On the 4 Dec 2026 data the Taycan (Fine Zoom
  0.209, published 0.22) and Ioniq 6 (0.223, published 0.21) stand out in no area.
* **v0.9.4: Results Library** (the "Compare Runs" panel). Every finished run is kept on the computer with its numbers,
  settings, car and flow field (`%LOCALAPPDATA%\BIRDaero\results\runs`, about 100 MB per run). Click a run to show
  it: its car is shown and selected (the other cars and their results are hidden), the Results panel shows that run's
  numbers, and the streamlines, slice and pressure / drag colours are rebuilt from that run (1–3 s). ◀ ▶ step through
  the runs. *Find Kept Runs* adds runs made in another file whose car is in this file. Fine Zoom factor refitted on
  16 cars (0.646 → 0.670); earlier Fine Zoom runs are shown with the new factor.

## Screenshots

**The add-on in Blender.** The *BIRDaero* tab in the sidebar holds the wind tunnel settings and the results
(calibrated Cd, drag force and power, lift, Reynolds number). The model shows the *BIRDaero Pressure* material, and
the color bar in the bottom right of the 3D view gives the Cp value of each colour and the pressure in pascals.

![Blender with the BIRDaero sidebar, the pressure colours on a VW ID.4 and the color bar](docs/images/ui_pressure_colorbar.jpg)

**Streamlines and surface pressure** on the VW ID.4 (FluidX3D, Fine). Streamlines are coloured by speed, the body by
pressure: the air piles up at the front (red) and speeds up over the edges of the bonnet and roof (blue, suction).

![Streamlines over the VW ID.4 with the surface pressure colours](docs/images/id4_streamlines_pressure.jpg)

## Repository layout

| Path | Contents |
|---|---|
| `birdaero/` | The Blender extension (Blender 4.2+ / 5.x). Zip this folder to install it. Its own [README](birdaero/README.md) covers installation, use, the engines and accuracy. |
| `birdaero/fluidx3d/` | `birdaero_setup.cpp`, the altered FluidX3D setup file the add-on compiles into its private FluidX3D checkout, with FluidX3D's licence. |
| `docs/images/` | The pictures in this README. |
| `tests/` | Offline tests: CPU solver, FluidX3D case round trip against a mock FluidX3D, OpenFOAM case generation and the full OpenFOAM run pipeline against a fake OpenFOAM. See [tests/README](tests/README.md). |

Branch `archive/v0.4.0-fluidx3d-spinning-wheels` keeps a shelved experiment (rotating wheels inside FluidX3D).

## Install

1. Zip the `birdaero` folder (the zip must contain the folder).
2. Blender → Edit → Preferences → Get Extensions → ⌄ → **Install from Disk…** → choose the zip.
3. The panel is in the 3D viewport sidebar (N) → **BIRDaero**.

## Licences

* The add-on (Python code, MIT): see [birdaero/LICENSE](birdaero/LICENSE). Based on Slipstream by
  Claas Kuhnen (MIT).
* `birdaero/fluidx3d/birdaero_setup.cpp` is an **altered FluidX3D source file** and falls under the
  [FluidX3D licence](birdaero/fluidx3d/LICENSE-FluidX3D.md) (© Dr. Moritz Lehmann): non-commercial use only,
  no military use. It is not part of, and not endorsed by, the original FluidX3D.
* OpenFOAM (GPL v3) is not included or modified; the add-on only writes its input files and reads its output.
