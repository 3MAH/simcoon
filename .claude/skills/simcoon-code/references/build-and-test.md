# Build and test recipes (macOS arm64 dev machine)

Verify before use: environments and build directories move.

## Environments

- `base` conda env is the **system** env: never install, rebuild or test there. A bare
  `python` is `base`. Always call `$ENV/bin/python` or activate a named env (`3mah` or a
  dedicated one).
- conda-forge only (armadillo, pytorch). No Homebrew libraries. One conda env = one OpenMP
  runtime. `KMP_DUPLICATE_LIB_OK=TRUE` hides a duplicate-runtime problem, it does not fix it.
  Diagnose with `python -m simcoon.doctor`.
- **`import simcoon` does not resolve to the checkout.** The `3mah` env holds a plain,
  non-editable install of an old master. Tests of new work either fail to import or, worse,
  pass against stale code. Always run through a shim and print `simcoon.__file__`:

```bash
source ml_framework/env.sh      # conda 3mah + PYTHONPATH shim + DYLD_LIBRARY_PATH=<build dir>
python -c "import simcoon; print(simcoon.__file__)"
```

  The shim is a directory holding `simcoon/` with symlinks to `python-setup/simcoon/*.py`
  plus the freshly built `_core` shared object (`ml_framework/pyshim`). Never use `nohup`
  with it: it strips `DYLD_LIBRARY_PATH`.

## Builds

```bash
# C++ library + gtests (standalone cmake; SDKROOT needed for Fortran -lSystem)
mkdir -p build/cpp && cd build/cpp
SDKROOT=$(xcrun --show-sdk-path) cmake ../.. -DSIMCOON_BUILD_TESTS=ON
make -j8 && ctest --output-on-failure      # executables in testBin/

# Python bindings only
cmake ../.. -DSIMCOON_BUILD_PYTHON=ON && make _core

# Full pip build (no gtest targets)
pip install -e . --no-build-isolation
```

After a change in the C++ solver loops or in any wrapper: rebuild `_core` before running pytest.

## Tests

```bash
KMP_DUPLICATE_LIB_OK=TRUE pytest simcoon-python-builder/test/test_core/ -v
```

- Finite-strain regression harness: `finite_strain_framework/scripts/regression_baseline.py`
  (`--compare` against `baseline.json`). After a tangent-only change, converged stress,
  strain and `Wm` must stay identical. A change to the stress route means regenerating the
  baseline, and saying so.
- Reference cases replayed from JSON: `simcoon-python-builder/test/test_core/test_reference_cases.py`
  (strain columns 8:14, stress 14:20 of the reference result files).
- Tangent tests to imitate: `test/Libraries/Umat/Ttangent_EPICP.cpp`,
  `Ttutorial_umat.cpp` (closed form + `assemble_continuum_tangent` + central FD Jacobian).
- CI narrowing probes: one case per test, plainest first, exonerate with cases that pass.
  If the diff is byte-identical to master but behaviour differs, stop bisecting the
  algorithm and read what the build wires around it (allocator, static init, GIL, link flags).

## Traps met on 2026-09-28 (standalone CMake build of a worktree)
- CMake picks armadillo from `$CONDA_PREFIX`; a shell whose `CONDA_PREFIX` is `base` links base's
  armadillo and fails with undefined `_wrapper2_dsytrf_` etc. Export `CONDA_PREFIX` (and `PATH`)
  to the test env before `cmake`.
- Do NOT set `DYLD_LIBRARY_PATH` for `ctest`: the gtest binaries already carry correct rpaths, and
  the override made 13 tests abort with `dyld: missing symbol called` and one hang. Use
  `env -u DYLD_LIBRARY_PATH ctest --timeout 300`.
- `SIMCOON_BUILD_TESTS=ON` writes `testBin/` (and plugin dylibs) into the SOURCE tree: never
  `git add -A` after such a build.
- Never route a shim run through `xargs` (or `make`): SIP-protected system binaries strip
  `DYLD_LIBRARY_PATH`, so `_core.so` silently loads the stale conda `libsimcoon` ("Symbol not found").
  In zsh split a file list with `${=VAR}` instead (an unquoted `$VAR` is NOT word-split).
- Python shim for a scratch build: a `simcoon/` dir of symlinks to `python-setup/simcoon/*` plus the
  built `_core.so`, with `PYTHONPATH=<shim> DYLD_LIBRARY_PATH=<build dir>`; check `simcoon.__file__`.
