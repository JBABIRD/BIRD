# Offline tests

Development tests that run without Blender, a GPU or OpenFOAM. Run them from the repository root with Python 3
and NumPy, for example `python3 tests/fx_roundtrip.py`.

| Script | What it checks |
|---|---|
| `sphere_test.py` | CPU solver (Quick Preview engine) on a sphere |
| `car_test.py` | CPU solver on a simple car shape |
| `fx_roundtrip.py` | FluidX3D case writing, voxelization and result reading against `mock_fx.py`, a mock FluidX3D that reads the case and writes outputs in the same binary layout as `slipstream_setup.cpp` |
| `of_case_test.py` | OpenFOAM case generation for test cars: watertight hull, wheel detection, frontal area, cell estimate |
| `of_pipeline_test.py` | The whole OpenFOAM run (Allrun script, progress parsing, stop, result readers) against the fake OpenFOAM in `fakefoam/` |

`fakefoam/` contains stand-ins for `blockMesh`, `decomposePar`, `snappyHexMesh`, `checkMesh`, `potentialFoam`,
`simpleFoam` and `mpirun` that print and write files in OpenFOAM's formats; `fakefoam/bashrc` puts them on the
`PATH`.

Environment variables:

* `SLIPSTREAM_TEST_CARS`: path to an `.npz` file with car triangles in tunnel axes, metres (one array per car,
  shape (n, 3, 3)), needed by the two OpenFOAM tests. Not included in the repository.
* `SLIPSTREAM_TEST_OUT`: where tests write cases (default `/tmp/slipstream_tests`).
