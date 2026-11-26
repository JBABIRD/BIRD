# Archive: v0.4.0 – spinning wheels inside FluidX3D (shelved)

This branch keeps an experiment that was **not released**. `main` continues from v0.3.6, where the FluidX3D engine
is validated; spinning wheels are offered by the OpenFOAM engine there instead (rotating wall boundary).

What this version tried, in the FluidX3D engine:

* Wheel detection from the triangles (kept: it moved to `wheels.py` on `main`).
* Tyre surfaces given the velocity of a wheel rolling on the moving road; road moving under the whole car.
* Stability needed seven fixes: contact plinth under each tyre, tyre ring only (rim still), hold rule near static
  bodywork, tangential-only wall velocity. Standard quality finally ran stably.
* The forces were then wrong: FluidX3D's force field also counts links between solid cells, and moving walls need
  Ladd's momentum correction. A patch of FluidX3D's `update_force_field` kernel (only fluid links, plus the
  correction) was written (`fx_backend.patch_kernel`) but never tested on a GPU.

Why it was shelved: rotating wheels change a car's drag by only a few percent, well below the ±11 % scatter that
comes from the models themselves, and the calibration already absorbs any average effect.

The altered FluidX3D files here are marked as such and fall under the FluidX3D licence
(`slipstream_aero/fluidx3d/LICENSE-FluidX3D.md`): non-commercial use only, no military use.
