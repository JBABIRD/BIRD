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

**Real cars** (game/Sketchfab models, moving road, Car calibration, v0.7.2, checked again on 29 Nov 2026 with a
cleaned set of models; 140 km/h, the first four at 100 km/h – Cd was the same at both speeds), against the
manufacturers' published values:

| Model | Electric car / Combustion type | BIRDaero Cd | Published | Error |
|---|---|---|---|---|
| Porsche Taycan | ✓ | 0.241 | 0.22 | +10 % |
| Zeekr 7X 2025 | ✓ | 0.265 | 0.247 | +7 % |
| VW ID.4 2021 | ✓ | 0.265 | 0.28 | −5 % |
| Hyundai Kona Electric 2024 | ✓ | 0.270 | 0.27 | 0 % |
| Hyundai Ioniq 6 2025 | ✓ | 0.226 | 0.21 | +7 % |
| Škoda Elroq 2025 | ✓ | 0.275 | 0.26 (0.261–0.281) | +6 % |
| Polestar 4 2026 | ✓ | 0.245 | 0.269 | −9 % |
| Polestar 3 2027 | ✓ | 0.282 | 0.29 | −3 % |
| Polestar 2 2020 | ✓ | 0.255 | 0.278 | −8 % |
| Geely E2 2026 | ✓ | 0.281 | 0.29 (evkx, not Geely) | −3 % |
| Lexus ES 300h | – Efficient (+0.02) | 0.246 | 0.26 | −5 % |
| Škoda Octavia 2024 | – Efficient (+0.02) | 0.246 | 0.24 (from) | +3 % |
| Škoda Octavia Combi 2024 | – Efficient (+0.02) | 0.253 | 0.26 (from) | −3 % |
| Škoda Kodiaq 2024 | – Efficient (+0.02) | 0.275 | 0.282 (0.281–0.309) | −3 % |
| VW Arteon 2022 | – Efficient (+0.02) | 0.244 | 0.265 | −8 % |
| AITO M9 2026 (EREV) | – Efficient (+0.02) | 0.283 | 0.26 | +9 % |
| Cupra Formentor 2021 | – Standard (+0.05) | 0.305 | 0.33 (review, not Cupra) | −8 % |
| Range Rover Velar 2018 | – Sport (+0.08) | 0.344 | 0.32 (best) – 0.36 (V6) | +1 % |
| Range Rover L405 | – Sport (+0.08) | 0.354 | 0.34 – 0.35 | +3 % |
| BMW M4 G82 2021 | – Sport (+0.08) | 0.315 | 0.34 | −7 % |
| Mercedes-AMG G63 2020 | – Sport (+0.08) | 0.379 | 0.55 | −31 % |
| Hyundai Ioniq 9 2026 | ✓ | 0.298 | 0.269 (rear-left door open in the model) | – |
| Lucid Air Sapphire 2024 | ✓ | 0.245 | 0.197 (Lucid Air; Sapphire not published) | – |
| Honda Civic RS 2024 | – Standard (+0.05) | 0.292 | not published | – |
| Honda Prelude 2026 | – Efficient (+0.02) | 0.263 | not published | – |
| Honda Vezel RS (HR-V) | – Efficient (+0.02) | 0.291 | not published | – |
| Geely Monjaro EM-i 2026 | – Efficient (+0.02) | 0.286 | not published | – |

21 cars with a published value: average error 6.6 %; without the G63, 5.4 % (worst 10 %). Electric cars 5.9 %,
combustion cars 4.9 % (without the G63). The Arteon, AITO M9 and Geely E2 were not used to set the calibration and
came within 3–9 %. Game models have a closed front and a smooth floor: right for an electric car, but a combustion car
also has radiator airflow and an exhaust, suspension and tank under the floor, so the add-on asks for the
*Combustion* type: **Efficient** +0.02 (radiator shutters, covered underbody: Octavia, Kodiaq, Arteon, Lexus ES,
AITO M9; measured 0.023), **Standard** +0.05 and **Sport / off-road** +0.08 (BMW M4, Range Rovers; 0.084).

**Limit: brick-shaped off-roaders.** The Mercedes-AMG G63 (published 0.55) comes out at 0.38, 31 % low: BIRDaero sees
far less difference between a box and a streamlined car than there really is. Treat results for G-Class, Defender or
Wrangler-type shapes as too low.

**Check the model first.** Imported models with door animations can sit with a door open or a tailgate part floating
(the Ioniq 9 model had its rear-left door ~24 cm open, the Polestar 4 model two tailgate parts 0.8 m above the roof;
the Ioniq 9 was left out, the Polestar 4 run without those parts). Check the *Measured* width and height under Real Length before a run.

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
variants is only about half the real one (the raw-Cd difference is the better estimate), and differences under ~5 %
(the SHIFT-SUV variants) are below what it can resolve.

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
