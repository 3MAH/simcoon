<p align="center">
  <a href="https://3mah.github.io/simcoon-docs/">
    <img src="https://raw.githubusercontent.com/3MAH/simcoon/master/docs/_static/simcoonLogos_ss_fond.png" alt="simcoon" width="70%">
  </a>
</p>

<p align="center">
  <b>Constitutive laws, material-point simulation and mean-field micromechanics for nonlinear and heterogeneous materials.</b>
</p>

<p align="center">
  <a href="https://3mah.github.io/simcoon-docs/"><img src="https://img.shields.io/badge/docs-GitHub%20Pages-24445c" alt="Documentation"></a>
  <a href="https://pypi.org/project/simcoon/"><img src="https://img.shields.io/pypi/v/simcoon?color=a61b29" alt="PyPI"></a>
  <a href="https://anaconda.org/set3mah/simcoon"><img src="https://img.shields.io/conda/vn/set3mah/simcoon?color=a61b29" alt="conda"></a>
  <a href="https://pypi.org/project/simcoon/"><img src="https://img.shields.io/pypi/pyversions/simcoon?color=24445c" alt="Python versions"></a>
  <a href="https://github.com/3MAH/simcoon/actions/workflows/ci.yml"><img src="https://github.com/3MAH/simcoon/actions/workflows/ci.yml/badge.svg" alt="Build and test"></a>
  <a href="https://github.com/3MAH/simcoon/actions/workflows/build.yml"><img src="https://github.com/3MAH/simcoon/actions/workflows/build.yml/badge.svg" alt="Python build and test"></a>
  <a href="https://github.com/3MAH/simcoon/blob/master/LICENSE"><img src="https://img.shields.io/badge/license-GPL--3.0-blue" alt="GPL-3.0"></a>
</p>

<p align="center">
  <a href="https://3mah.github.io/simcoon-docs/examples/index.html"><img src="https://raw.githubusercontent.com/3MAH/simcoon/master/docs/_static/hero.png" alt="Cyclic plasticity, adiabatic superelasticity and mean-field homogenization computed with simcoon" width="100%"></a>
</p>

**simcoon** is a C++ library with a Python interface. It provides constitutive
laws (elastoplasticity, viscoelasticity, hyperelasticity, shape memory alloys,
damage), a thermomechanical material-point solver under mixed strain and stress
control, finite-strain kinematics with several objective rates, and mean-field
homogenization of composites. Its laws serve as user materials in
[fedoo](https://github.com/3MAH/fedoo), Abaqus and Ansys, on microstructures
generated with [microgen](https://github.com/3MAH/microgen).

- **Constitutive laws**: isotropic and kinematic hardening (Chaboche, Johnson-Cook),
  anisotropic criteria, Prony viscoelasticity, hyperelastic potentials (Neo-Hookean,
  Mooney-Rivlin, Ogden, Holzapfel-Gasser-Ogden), shape memory alloys with
  transformation and reorientation.
- **Modular laws**: compose elasticity, criteria, hardening, viscoelastic and damage
  mechanisms from Python, without writing C++.
- **Finite strain**: logarithmic strain transported by the polar rotation (log_R,
  the default), Jaumann and Green-Naghdi rates, Kirchhoff stress, consistent tangents.
- **Thermomechanics**: coupled heat equation at the material point, energy balance.
- **Micromechanics**: Eshelby tensors, Mori-Tanaka and self-consistent schemes.
- **Identification**: fit parameters with `scipy.optimize` and the simcoon parameter keys.
- **Python and ML laws**: write a law in Python or plug a trained network into the same solver.

Hello, elastoplasticity
-----------------------

```python
import numpy as np
from simcoon import solver

props = np.array([70000.0, 0.3, 1.0e-5, 300.0, 1000.0, 0.3])  # E, nu, alpha, sigma_Y, k, m
load = solver.StepMeca(control="stress", value=[450.0, 0, 0, 0, 0, 0], ninc=100)
unload = solver.StepMeca(control="stress", value=[0.0, 0, 0, 0, 0, 0], ninc=100)

res = solver.solve(solver.Block(steps=[load, unload], ncycle=3), "EPICP", props, nstatev=8)
print(res["Strain"][0, -1], res["Stress"][0, -1])
```

`solver.solve` runs the loading blocks in memory and returns the whole history as
numpy arrays. The [gallery of examples](https://3mah.github.io/simcoon-docs/examples/index.html)
covers every family of laws, and the [list of constitutive laws](https://3mah.github.io/simcoon-docs/simulation/umat_catalog.html)
gives their parameters.

Install
-------

```bash
pip install simcoon                                 # wheels for Linux, macOS (arm64) and Windows
conda install -c conda-forge -c set3mah simcoon     # or with conda
```

Python 3.10 to 3.14. Building from source and the development workflow are described
[below](#installation).

Examples
--------

Click on an image to open the example in the [gallery](https://3mah.github.io/simcoon-docs/examples/index.html) of the
documentation. The images are rendered by the documentation build, so they show the current
version of each example.

### Plasticity

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/EPCHA.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_EPCHA_001.png" alt="Chaboche cyclic plasticity" title="Chaboche cyclic plasticity" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/thermomechanical/EPICP.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_EPICP_001.png" alt="Isotropic hardening with self-heating" title="Isotropic hardening with self-heating" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/thermomechanical/EPKCP.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_EPKCP_001.png" alt="Kinematic hardening with self-heating" title="Kinematic hardening with self-heating" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/thermomechanical/EPJCK.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_EPJCK_001.png" alt="Johnson-Cook: strain rate and self-heating" title="Johnson-Cook: strain rate and self-heating" height="150"></a>
</p>

### Modular laws

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/MODUL.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_MODUL_001.png" alt="Law composed from Python blocks" title="Law composed from Python blocks" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/MODUL_closest_point.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_MODUL_closest_point_001.png" alt="Closest-point integrator" title="Closest-point integrator" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/MODUL_finite.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_MODUL_finite_001.png" alt="Modular law at finite strain" title="Modular law at finite strain" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/MODUL_hyper_visco.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_MODUL_hyper_visco_001.png" alt="Hyper-viscoelastic composition" title="Hyper-viscoelastic composition" height="150"></a>
</p>

### Viscoelasticity

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/ZENER_N.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_ZENER_N_001.png" alt="Generalized Zener model" title="Generalized Zener model" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/PRONY_N.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_PRONY_N_001.png" alt="Prony series" title="Prony series" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/thermomechanical/ZENER.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_ZENER_001.png" alt="Zener model with thermal coupling" title="Zener model with thermal coupling" height="150"></a>
</p>

### Shape memory alloys

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/thermomechanical/SMA_T.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_SMA_T_001.png" alt="Superelastic cycles with thermomechanical coupling" title="Superelastic cycles with thermomechanical coupling" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/SMA_TR.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_SMA_TR_001.png" alt="Transformation and reorientation" title="Transformation and reorientation" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/mechanical/SMA_TR.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_SMA_TR_002.png" alt="Shape memory path: loading, unloading, heating" title="Shape memory path: loading, unloading, heating" height="150"></a>
</p>

### Hyperelasticity

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/hyperelasticity/HYPER_umat.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_HYPER_umat_001.png" alt="Hyperelastic laws against Treloar's data" title="Hyperelastic laws against Treloar's data" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/hyperelasticity/GOH2006_tube_inflation.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_GOH2006_tube_inflation_001.png" alt="Arterial wall, tube inflation" title="Arterial wall, tube inflation" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/hyperelasticity/hyperelastic_umat_identification.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_hyperelastic_umat_identification_001.png" alt="Mooney-Rivlin identification on Treloar's data" title="Mooney-Rivlin identification on Treloar's data" height="150"></a>
</p>

### Finite strain and continuum mechanics

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/analysis/objective_rates.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_objective_rates_001.png" alt="Objective rates compared" title="Objective rates compared" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/continuum_mechanics/yield_criteria.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_yield_criteria_001.png" alt="Yield criteria" title="Yield criteria" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/analysis/directional_stiffness.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_directional_stiffness_001.png" alt="Directional stiffness of a cubic material" title="Directional stiffness of a cubic material" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/analysis/convergence_study.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_convergence_study_001.png" alt="Increment size convergence" title="Increment size convergence" height="150"></a>
</p>

### Micromechanics

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/heterogeneous/effective_props.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_effective_props_002.png" alt="Inclusion shape and effective stiffness" title="Inclusion shape and effective stiffness" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/analysis/eshelby_numerical_vs_analytical.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_eshelby_numerical_vs_analytical_001.png" alt="Eshelby tensor, numerical and analytical" title="Eshelby tensor, numerical and analytical" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/heterogeneous/composite_parameter_identification.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_composite_parameter_identification_001.png" alt="Reinforcement properties by inverse identification" title="Reinforcement properties by inverse identification" height="150"></a>
</p>

### Identification and Python laws

<p>
<a href="https://3mah.github.io/simcoon-docs/examples/identification/chaboche_cyclic_identification.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_chaboche_cyclic_identification_001.png" alt="Chaboche parameters from cyclic tests" title="Chaboche parameters from cyclic tests" height="150"></a>
<a href="https://3mah.github.io/simcoon-docs/examples/ml/pyumat_numpy_j2.html"><img src="https://3mah.github.io/simcoon-docs/_images/sphx_glr_pyumat_numpy_j2_001.png" alt="A law written in numpy" title="A law written in numpy" height="150"></a>
</p>

Documentation
-------------

The documentation is online at **https://3mah.github.io/simcoon-docs/**. To build it
locally (Sphinx, breathe and doxygen; the gallery runs the examples):

```bash
conda install -c conda-forge doxygen
pip install -r docs/requirements.txt
cd docs && make html   # then open _build/html/index.html
```

The 3MAH ecosystem
------------------

| | |
|---|---|
| [**microgen**](https://github.com/3MAH/microgen) | Geometry and periodic meshes of microstructures |
| [**fedoo**](https://github.com/3MAH/fedoo) | Nonlinear finite elements and periodic homogenization |
| **simcoon** | Constitutive laws and mean-field micromechanics |

Installation
------------

### Option 1: Install from Conda (Recommended)

The simplest way to install simcoon is directly with conda:

```bash
conda install -c conda-forge -c set3mah simcoon
```

In case of conflicts, create a new conda environment:
```bash
conda create --name simcoon_env
conda activate simcoon_env
conda install -c conda-forge -c set3mah simcoon
```

### Option 2: Install from PyPI

```bash
pip install simcoon
```

Prebuilt wheels are available for:
- Linux (x86_64, aarch64)
- macOS (arm64, requires macOS 14.0+)
- Windows (x64)

**If no compatible wheel is available** (e.g., older macOS versions), pip will attempt to build from source. In this case, install Armadillo (>= 12.6) first — it is the only system dependency not bundled in the wheels.

Using conda (requires `--no-build-isolation` so CMake can find conda packages):
```bash
conda install -c conda-forge armadillo
pip install scikit-build-core pybind11 numpy  # build dependencies
pip install simcoon --no-binary simcoon --no-build-isolation
```

Using apt (Debian/Ubuntu):
```bash
sudo apt-get install libarmadillo-dev
pip install simcoon --no-binary simcoon
```

BLAS and LAPACK are found automatically (Accelerate on macOS, system libraries on Linux).

### Option 3: Build from Source

<details>
<summary>Prerequisites, build instructions and development workflow</summary>

#### Prerequisites

Create and activate a conda environment:
```bash
conda create --name simcoon_build
conda activate simcoon_build
```

Install required dependencies:
```bash
# Compilers and build tools
conda install -c conda-forge cxx-compiler fortran-compiler cmake ninja

# Libraries
conda install -c conda-forge armadillo pybind11 numpy gtest

# Python testing
pip install pytest
```

For x86 architectures, you may also need MKL:
```bash
conda install -c conda-forge mkl
```

#### Build Instructions (without conda)

1. Clone or download the repository:
```bash
git clone https://github.com/3MAH/simcoon.git
cd simcoon
```

2. Install required dependencies using your system's package manager.

- On Debian/Ubuntu:

```bash
sudo apt-get install libarmadillo-dev libgtest-dev ninja-build
```

- On macOS: use the conda environment (`environment_arm64.yml`, conda-forge armadillo and gtest). Do not use Homebrew packages inside a conda environment: they bring a second OpenMP runtime (see the installation docs, "Duplicate OpenMP runtimes on macOS"; check with `python -m simcoon.doctor`).

- On Windows with vcpkg:

```powershell
vcpkg install armadillo gtest
```

3. Configure and build the project:

**For Python users** (recommended):
```bash
pip install .
```

**For C++ development:**
```bash
# Configure and build
cmake -S . -B build -G Ninja -D CMAKE_BUILD_TYPE=Release
cmake --build build

# Run C++ tests
ctest --test-dir build --output-on-failure
```

#### Development Workflow

For active development with both C++ and Python:

```bash
# Install build dependencies first
uv pip install scikit-build-core pybind11 numpy

# Editable install (uv applies --no-build-isolation automatically via pyproject.toml)
uv pip install -e .[dev]

# After modifying C++ files, rebuild directly
cmake --build build/cp*

# Python changes take effect immediately (no rebuild needed)
```

The editable install creates a build directory at `build/{wheel_tag}` (e.g., `build/cp312-cp312-linux_x86_64`). The `[tool.uv]` config in `pyproject.toml` disables build isolation for simcoon, ensuring the CMake cache references your actual Python environment, enabling direct `cmake --build` commands for incremental rebuilds.

**Auto-rebuild on import**: Importing simcoon will automatically trigger a cmake rebuild if C++ files have changed:
```bash
python -c "import simcoon"  # Rebuilds if needed
uv run python -c "import simcoon"  # Also works
```

**Note**: If you add new C++ source files, re-run `uv pip install -e .[dev]` to reconfigure.

#### Build Options

- `SIMCOON_BUILD_TESTS` (default: ON) - Build C++ tests (CMake only)

#### Notes for macOS

For numpy versions earlier than 1.26.4 using the Accelerate framework:
```bash
pip install cython
pip install --no-binary :all: numpy
```

</details>

About
-----

simcoon is developed by the [3MAH](https://3mah.github.io/) group, mainly at
Université Grenoble Alpes (TIMC) and the University of Bordeaux (I2M), with
contributions from LEM3 (Metz) and TU Bergakademie Freiberg. It is released under
the GNU General Public License, version 3.

Authors and contributors
------------------------

* [Yves Chemisky](https://github.com/chemiskyy)

The [contributors page](https://github.com/3MAH/simcoon/graphs/contributors) lists everyone who
has contributed to the code.
