# BIRD – Slipstream Aero for Blender

A virtual wind tunnel inside Blender: select a car (or any model), press **Run**, and get drag and lift
coefficients, streamlines, a pressure-coloured surface and a velocity slice plane, all as Blender objects.

It started as a Blender port of [cekuhnen/Slipstream](https://github.com/cekuhnen/Slipstream), a browser wind
tunnel, and grew into an add-on with three engines:

| Engine | What it is | Status |
|---|---|---|
| **FluidX3D (GPU)** | [FluidX3D](https://github.com/ProjectPhysX/FluidX3D) lattice Boltzmann LES on the graphics card, at the real Reynolds number, calibrated on the DrivAerML reference car | **Validated** (see below) |
| **OpenFOAM (CPU)** | [OpenFOAM v2606](https://www.openfoam.com) in WSL2: snappyHexMesh + steady RANS (k-ω SST), no calibration needed | **Experimental**: the pipeline runs end to end, but no validated result yet |
| **Quick Preview (CPU)** | NumPy port of the original Slipstream solver | Pictures only |

Neither FluidX3D nor OpenFOAM is included: the add-on downloads and builds FluidX3D on first use, and OpenFOAM is
installed by the user in WSL2 (steps in the add-on README).

## Validation (FluidX3D engine, Fine quality, moving road, 100 km/h)

Calibrated drag coefficients of four game/Sketchfab car models against the manufacturers' published values:

| Model | Calibrated Cd | Published | Error |
|---|---|---|---|
| Porsche Taycan | 0.241 | 0.22 | +10 % |
| Lexus ES 300h (flat underbody) | 0.226 | 0.26 | −13 % |
| Zeekr 7X 2025 (flat underbody) | 0.265 | 0.247 | +7 % |
| VW ID.4 2021 (flat underbody) | 0.265 | 0.28 | −5 % |

The calibration factor that would match each car exactly averages 0.541 ± 0.060 across the four, within 1 % of the
DrivAerML factor the add-on uses (0.537): no overall bias. The remaining ±11 % scatter comes mostly from what the
models leave out (underbody detail, grille openings). Comparing variants of the same model is the most reliable use.

## Repository layout

| Path | Contents |
|---|---|
| `slipstream_aero/` | The Blender extension (Blender 4.2+ / 5.x). Zip this folder to install it. Its own [README](slipstream_aero/README.md) covers installation, use, the engines and accuracy. |
| `slipstream_aero/fluidx3d/` | `slipstream_setup.cpp`, the altered FluidX3D setup file the add-on compiles into its private FluidX3D checkout, with FluidX3D's licence. |
| `tests/` | Offline tests: CPU solver, FluidX3D case round trip against a mock FluidX3D, OpenFOAM case generation and the full OpenFOAM run pipeline against a fake OpenFOAM. See [tests/README](tests/README.md). |

Branch `archive/v0.4.0-fluidx3d-spinning-wheels` keeps a shelved experiment (rotating wheels inside FluidX3D).

## Install

1. Zip the `slipstream_aero` folder (the zip must contain the folder).
2. Blender → Edit → Preferences → Get Extensions → ⌄ → **Install from Disk…** → choose the zip.
3. The panel is in the 3D viewport sidebar (N) → **Slipstream**.

## Licences

* The add-on (Python code, MIT): see [slipstream_aero/LICENSE](slipstream_aero/LICENSE). Based on Slipstream by
  Claas Kuhnen (MIT).
* `slipstream_aero/fluidx3d/slipstream_setup.cpp` is an **altered FluidX3D source file** and falls under the
  [FluidX3D licence](slipstream_aero/fluidx3d/LICENSE-FluidX3D.md) (© Dr. Moritz Lehmann): non-commercial use only,
  no military use. It is not part of, and not endorsed by, the original FluidX3D.
* OpenFOAM (GPL v3) is not included or modified; the add-on only writes its input files and reads its output.
