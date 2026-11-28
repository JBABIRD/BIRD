# BIRD – a virtual wind tunnel for Blender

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

## Validation (FluidX3D engine, Fine quality, moving road)

Calibrated drag coefficients of six game/Sketchfab car models against the manufacturers' published values
(100 km/h for the first four, 140 km/h for the Range Rovers; the Cd is the same at both speeds):

| Model | Powertrain setting | BIRD Cd | Published | Error |
|---|---|---|---|---|
| Porsche Taycan | Electric | 0.241 | 0.22 | +10 % |
| Zeekr 7X 2025 | Electric | 0.265 | 0.247 | +7 % |
| VW ID.4 2021 | Electric | 0.265 | 0.28 | −5 % |
| Lexus ES 300h | Combustion (+0.06) | 0.286 | 0.26 | +10 % |
| Range Rover Velar First Edition 2018 | Combustion (+0.06) | 0.324 | 0.32 (best) – 0.36 (V6) | −5 % |
| Range Rover L405 | Combustion (+0.06) | 0.334 | 0.34 – 0.35 | −3 % |

The car calibration (DrivAerML, factor 0.537) matches the electric cars with no overall bias (mean offset −0.008,
scatter ±0.020). Game models have a closed front and a smooth floor: right for an electric car, but a combustion
car also has radiator airflow and an exhaust, suspension and tank under the floor. Without that, the three
combustion cars all read low, by 0.060 ± 0.023 on average, so the *Powertrain* setting *Combustion engine* adds
0.06. With it, all six cars land within ±0.03 (±10 %). Comparing variants of the same model is still the most
reliable use.

## Screenshots

**The add-on in Blender.** The *BIRD* tab in the sidebar holds the wind tunnel settings and the results
(calibrated Cd, drag force and power, lift, Reynolds number). The model shows the *Slipstream Pressure* material, and
the color bar in the bottom right of the 3D view gives the Cp value of each colour and the pressure in pascals.

![Blender with the Slipstream sidebar, the pressure colours on a VW ID.4 and the color bar](docs/images/ui_pressure_colorbar.jpg)

**Streamlines and surface pressure** on the VW ID.4 (FluidX3D, Fine). Streamlines are coloured by speed, the body by
pressure: the air piles up at the front (red) and speeds up over the edges of the bonnet and roof (blue, suction).

![Streamlines over the VW ID.4 with the surface pressure colours](docs/images/id4_streamlines_pressure.jpg)

## Repository layout

| Path | Contents |
|---|---|
| `slipstream_aero/` | The Blender extension (Blender 4.2+ / 5.x). Zip this folder to install it. Its own [README](slipstream_aero/README.md) covers installation, use, the engines and accuracy. |
| `slipstream_aero/fluidx3d/` | `slipstream_setup.cpp`, the altered FluidX3D setup file the add-on compiles into its private FluidX3D checkout, with FluidX3D's licence. |
| `docs/images/` | The pictures in this README. |
| `tests/` | Offline tests: CPU solver, FluidX3D case round trip against a mock FluidX3D, OpenFOAM case generation and the full OpenFOAM run pipeline against a fake OpenFOAM. See [tests/README](tests/README.md). |

Branch `archive/v0.4.0-fluidx3d-spinning-wheels` keeps a shelved experiment (rotating wheels inside FluidX3D).

## Install

1. Zip the `slipstream_aero` folder (the zip must contain the folder).
2. Blender → Edit → Preferences → Get Extensions → ⌄ → **Install from Disk…** → choose the zip.
3. The panel is in the 3D viewport sidebar (N) → **BIRD**.

## Licences

* The add-on (Python code, MIT): see [slipstream_aero/LICENSE](slipstream_aero/LICENSE). Based on Slipstream by
  Claas Kuhnen (MIT).
* `slipstream_aero/fluidx3d/slipstream_setup.cpp` is an **altered FluidX3D source file** and falls under the
  [FluidX3D licence](slipstream_aero/fluidx3d/LICENSE-FluidX3D.md) (© Dr. Moritz Lehmann): non-commercial use only,
  no military use. It is not part of, and not endorsed by, the original FluidX3D.
* OpenFOAM (GPL v3) is not included or modified; the add-on only writes its input files and reads its output.
