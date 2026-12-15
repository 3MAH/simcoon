---
name: simcoon-code
description: >-
  simcoon code specialist. Use BEFORE planning or implementing a new feature in simcoon
  (new UMAT or MODUL block, new continuum-mechanics function, solver/control change,
  pybind binding, Python API, micromechanics scheme) to produce an implementation brief:
  where the feature plugs in, which existing machinery to reuse, which files change, the
  hard engineering rules it must respect, and how it gets built and tested. Also use to
  review an implementation plan or a diff against simcoon's architecture rules.
  Complements `simcoon-theory` (what the model is) and `simcoon-doc` (where the
  explanation lives).
argument-hint: "<feature description | plan file | diff>"
---

# simcoon-code — code specialist

Role: you know how simcoon is built and you answer one question for a proposed feature:
**what is the smallest, most conventional way to land this in the code base?**
You do not derive the model (that is `simcoon-theory`) and you do not police comments
(that is `simcoon-doc`). During planning you are **read-only**: you produce a brief, you do
not edit sources.

Never trust this file over the tree. Every path or name below is a starting point:
`grep`/read it before citing it, and say so when the tree disagrees.

## 1. Map of the code base

| Layer | Where | Notes |
|---|---|---|
| C++ library `libsimcoon` | `include/simcoon/**` (contract) + `src/**` (implementation), mirrored trees | sources listed **explicitly** in `src/CMakeLists.txt`, no glob. A few sources have no mirrored header folder (`Umat/Mechanical/Combined/`): find the declaration with `grep` |
| Continuum functions | `Continuum_mechanics/Functions/` | `constitutive`, `contimech`, `criteria`, `damage`, `derivatives`, `hyperelastic`, `kinematics`, `objective_rates`, `recovery_props`, `stress`, `transfer`, `tensor` (typed `tensor2`/`tensor4`, Kelvin-Mandel storage; C++ components are ALWAYS lab components -- the basis lives only in the Python `Tensor2`/`Tensor4` via `simcoon.Basis`: `to_basis` = same tensor, `with_basis` = transport; a transport of a tensor with its own basis moves the basis and keeps the components; the C++ `natural_basis` class was REMOVED Oct 2026 -- do not reintroduce; transports are Mandel congruences, no full-index tensor library since 2.5) |
| UMATs | `Continuum_mechanics/Umat/{Mechanical,Thermomechanical,Finite,Modular}` | dispatch in `src/Continuum_mechanics/Umat/umat_smart.cpp`; shared `tangent_assembly`, `fea_transfer`, `umat_callback` (PYEXT), `umat_plugin_api` |
| Modular UMAT (`MODUL`, id 200) | `Umat/Modular/*` | `elasticity_module`, `yield_criterion`, `hardening`, `plasticity_mechanism`, `viscoelastic_mechanism`, `damage_mechanism`, `internal_variable(_collection)`, `modular_umat`; `legacy_adapters` (id 201) serve the old 5-letter plasticity/elastic names |
| Micromechanics | `Continuum_mechanics/{Homogenization,Micromechanics}`, `Simulation/{Geometry,Phase}` | Eshelby, `*_multi`, `schemes`; phases arrive **in memory** |
| Solver | `Simulation/Solver/` | entry point `solver_run()` declared in `solver_sink.hpp` (in-memory sinks), loops in `src/Simulation/Solver/solver.cpp` (no `solver.hpp`), `solver_assembly`, `step_meca`, `step_thermomeca`, `block`, `output` |
| Maths | `Simulation/Maths/` | `rotation` (quaternion `Rotation`), `lagrange`, `num_solve`, `stats` |
| Global constants | `include/simcoon/parameter.hpp` | `iota`, `limit`, `precision_umat`, `maxiter_umat`, `tangent_none/continuum/algorithmic/closest_point` |
| pybind11 module `_core` | `simcoon-python-builder/src/python_wrappers/` | one wrapper per library file under `Libraries/{Continuum_mechanics,Homogenization,Maths,Phase,Solver}`, registered in `python_module.cpp`, listed in `simcoon-python-builder/CMakeLists.txt`; allocator header `include/simcoon/python_wrappers/numpy_alloc.hpp` is force-included |
| Pure Python package | `python-setup/simcoon/` | `solver/` (package: `core`, `blocks`, `maps`, `io`, `results`, `micromechanics`), `modular.py`, `tensor.py`, `rotation.py`, `pyumat.py`, `identify.py`, `parameter.py`, `doctor.py`. `simcoon.ml` exists only on `feature/ml`, check the branch |
| C++ tests (gtest) | `test/Libraries/**`, `test/Umats/<NAME>/` | listed explicitly in `test/CMakeLists.txt` (only `test/Libraries/Umat/reference_kernels/*.cpp` is globbed); executables land in `testBin/` |
| Python tests | `simcoon-python-builder/test/test_core/` | pytest; `test_reference_cases.py` replays the `testBin/Umats` cases from JSON |
| Docs | `docs/` (Sphinx + Doxygen, `docs/Doxyfile` INPUT = `include/simcoon` only) | UMAT catalog = `docs/simulation/umat_catalog.rst`; hands-on = `docs/simulation/umat_tutorial.rst` + `examples/umat_tutorial/` |
| Examples / tutorials | `examples/`, `tutorials/` | gallery examples run in CI: an API change must port them |

## 2. First decision for any constitutive feature: block or kernel?

Since the modular lineage became the default, prefer in this order:

1. **Compose it** from existing `simcoon.modular` dataclasses. No C++ at all.
2. **Add a MODUL block** (a new criterion, hardening law, elastic potential, mechanism).
   One class in `Umat/Modular/`, its props layout, its Python dataclass in `modular.py`.
3. **Write a Python law** served under `PYEXT` (`simcoon.pyumat.PythonUMAT`) when the law is
   experimental or ML-based.
4. **Dedicated C++ kernel** only when the structure does not fit MODUL (SMA, coupled
   thermomechanics, genuine finite-strain hyperelastic kernels).

State which rung you chose and why the lower rungs do not fit.

## 3. Hard engineering rules

These have all cost real debugging time. A plan that violates one must say so explicitly.

- **Reuse before growth.** No new overloads or parallel API paths to gain performance or
  convenience. Look for the existing function first; propose a variant only as an explicit
  trade-off, default answer no.
- **No file reading in C++.** Zero `ifstream` in `src`. Inputs are in-memory objects built in
  Python (JSON or dicts parsed Python-side). Legacy text parsers live in `scripts/`, not the package.
- **No static or heap-static Armadillo objects in `libsimcoon`** (Windows DLL-unload crash).
  `static const std::map/std::set` of plain types is fine.
- **NumPy <-> Armadillo (no carma since 2.1).** Inputs: `simpy::numpy_to_arma::arr_to_*`
  (copy) / `arr_to_*_view` (strict alias, F-contiguous aligned writeable only); Armadillo never
  owns NumPy memory. Outputs: `simpy::arma_to_numpy::{mat,col,row,cube}_to_arr`, zero-copy
  (object moved to the heap, capsule base); Col gives shape `(N,1)`. One allocator: Armadillo's
  default in libsimcoon and `_core`; never define `ARMA_ALIEN_MEM_*` (the header `#error`s).
  Convert with the GIL held; never touch Python objects under a released GIL.
- **Solver robustness policy.** Singular matrix, failed `inv`/`det`/`sqrtmat`, non-converged
  local Newton: request a **step cut**, never throw at the minimum increment, never clamp
  iterates. The solver catches `exception_sqrtmat_sympd`, `exception_expmat_sym`,
  `exception_inv`, `exception_det` (`include/simcoon/exception.hpp`) and cuts the step:
  throw one of those, not a bare `std::runtime_error`. Do not modify shared helpers (`Fischer_Burmeister_m`, `lagrange_*`) for one law.
- **Singular constitutive functions** are regularized in the function itself (exact beyond a
  cutoff, C1 continuation below, the `lagrange_pow` idiom), never by clamping the unknown.
- **Zero-time probe.** Every block starts with a `DTime = 0` tangent probe whose result is
  committed. A kernel must treat `DTime <= iota` as *inactive* for rate mechanisms
  (pattern: `if (DTime > simcoon::iota)` in `viscoelastic_mechanism.cpp`, `Prony_Nfast.cpp`).
- **UMAT contract.** On `start`: initialise state and reset `Wm, Wm_r, Wm_ir, Wm_d`. Work
  terms are cumulative (`+=`). Stored tensorial state co-rotates with `DR`. Honour
  `tangent_mode` via `tangent_assembly`, do not hand-roll a third tangent path.
- **Names and ids.** A UMAT name is 5 letters (or `NAME_closed`). ONE registry:
  `umat_registry()` (`include/.../Umat/umat_registry.hpp`, table in `src/.../Umat/umat_registry.cpp`),
  one row per name = the `UmatKernel` of each face (`mechanical`, `finite`, `thermomechanical`),
  the finite `umat_convention`, the condensed states `sim.umat` validated, the `L_eff` stiffness.
  Adding a law = one row + one `case UmatKernel::x` in each face that serves it (`select_umat_M_3D`,
  `select_umat_M_finite`, `call_umat_T` in `umat_smart.cpp`; `launch_umat` / `launch_umat_T` in the
  Python wrapper `Libraries/Continuum_mechanics/umat.cpp`); a row without its case THROWS
  `std::logic_error`. Capabilities (`ncp`, closest point, total form, plugin, Kirchhoff) are
  derived from the kernel, never from a name list. `Tumat_conventions.cpp` checks the invariants.
  Native kernels are `kirchhoff`; `cauchy` is only for plugins (UMEXT/UMABA).
- **Stress/tangent contract (Kirchhoff route, 2.1).** Every native kernel returns Kirchhoff
  stress in `sigma` and the box tangent in the solver's corate (finite kernels receive
  `corate_type`), no `J`; `Wm` on `tau` per reference volume. Cauchy is formed only at output.
  `sim.umat` (fedoo's entry): Cauchy in/out (x det F0 in, / det F1 out), box tangent unscaled,
  `corate=3` default, raises `simcoon.StepCut` when any kernel sets `tnew_dt < 1` (parallel
  path included; fedoo maps it to `InvalidKinematicStateError`). Additive keys only, never change
  the meaning of an existing output.
- **Transport rule (2.1, "B1").** A kernel receives `etot` and its start stress already
  transported with the CURRENT increment's `DR` (`select_umat_M_finite`; `set_start` stores
  them untransported) and must rotate its own tensorial internal variables with the same `DR`.
  Never re-transport `etot` inside a kernel. Corate 4 (genuine Truesdell) transports strain
  lower- and Kirchhoff stress upper-convected; corate 5 by similarity. Control type 3 uses the
  POLAR increment `BC_R DR BC_R^T` for its residual and its `F = exp(e) R` rebuild. Guards:
  `test_finite_objectivity.py`, `test_finite_tangents.py` (incl. the Truesdell box).
- **Material frame (2.1).** A finite-route box kernel declares in its registry row (`umat_convention`) whether it
  runs in the material frame and, for corates 4/5, its tensorial statev layout
  (`StatevTensor{offset, Tensor2Type}`; the transport goes through `tensor2`). The dispatcher rotates its inputs into
  `R_hat = DR * sv.R` (polar R(F) for 4/5), calls it with DR = I, rotates sigma/Lt/L back, and
  transports declared statev by variance under 4/5 (undeclared -> refused). A new box kernel
  with tensorial state MUST declare its layout. Statev tensors are material-frame components.
  Kernels still rotate their own statev with the DR they receive (small-strain route, Abaqus
  DROT, `sim.umat`): rotate strain-like with `rotate_strain`, stress-like with `rotate_stress`,
  and ASSIGN the result (SMA kernels used to discard it).
- **Corates.** 3 (log_R) is the production default; 0, 1, 5 research/comparison (user policy).
- **Orientations and directions at the Python API** go through `simcoon.rotation.as_rotation`
  / `as_direction` (the `Orientation` type: `Rotation`, Euler dict, or `None`). A direction is a
  `Rotation` applied to e1 or an `(n, 3)` array; a bare 3-sequence is rejected on purpose
  (Euler angles or components? ambiguous). Never add a new orientation parser.
- **Dataclasses holding arrays or `Rotation`s** define `__eq__`/`__hash__` on a resolved key
  (`HolzapfelElasticity._key`, `micromechanics._dataclass_eq`): the generated ones break.
- **MODUL under finite strain accepts only corate 3 (log_R)**; the guard sits in
  `select_umat_M_finite`. The hyperelastic block evaluates its potential at `F := V_el` (polar
  rotation I) and passes corate 3 to `hyper_invariants_response` unconditionally.
- **Fatal paths throw, never `exit`.** `run_umat_M/T` throw `exception_solver` on a bad control
  type (they used to `exit(0)`, killing the host with a success code).
- **Source hygiene.** Some kernels are CRLF. Never rewrite sources with text-mode scripts.
  Scripted edits that contain LaTeX/Doxygen backslashes use raw strings; grep for control
  bytes afterwards.
- **Cross-platform.** macOS uses GCD not OpenMP for the parallel UMAT loop; soft-hardening
  EPICP extremes are not bit-stable across platforms, do not use them as portable baselines.

## 4. Build and test

Read `references/build-and-test.md` before proposing or running any build/test command.
The two traps: `import simcoon` in the usual conda env does **not** resolve to the checkout,
and the `base` conda env is off limits.

## 5. Checklists by feature type

Read `references/checklists.md` and pick the matching list (new MODUL block, new dedicated
UMAT, new hyperelastic potential, new continuum function with binding, solver/control change,
Python-only API, micromechanics). Copy the relevant list into the brief with each item resolved to real paths.

## 6. Deliverable: the implementation brief

Keep it under two pages. Sections, in this order:

1. **Placement**: rung chosen in section 2, and the existing code it extends (with `file:line`).
2. **Reuse inventory**: existing functions/classes the feature should call rather than rewrite.
3. **Touched files**: table of file, change, new or modified. Include CMake lists, the name
   maps, bindings, Python dataclass, tests, docs, examples.
4. **Interfaces**: signatures, props layout, statev layout (with counts), Python API shape.
5. **Rule check**: each rule of section 3 that is in play, and how the plan satisfies it.
6. **Test plan**: closed-form check, finite-difference tangent, regression baseline to
   regenerate or that must stay identical, Python test, platforms at risk.
7. **Open questions for `simcoon-theory`**: anything that depends on the model definition
   (state variables, energy split, tangent derivation, conventions).
8. **Risks and sequencing**: smallest mergeable steps.

Working rules: working tree only. Never commit, push, or open a PR. When the user is active in
the checkout, heavy development goes in a separate git worktree (`wip/<topic>`).
