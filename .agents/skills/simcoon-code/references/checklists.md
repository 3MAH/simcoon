# Feature checklists

Resolve every item to a real path in the current tree before putting it in a brief.

## A. New MODUL block (criterion, hardening, elastic potential, mechanism)

- [ ] Class in `include/simcoon/Continuum_mechanics/Umat/Modular/<block>.hpp` + `src/` twin.
      A mechanism implements the `StrainMechanism` interface (`strain_mechanism.hpp`):
      `configure`, `register_variables`, `num_constraints`, `compute_constraints`,
      `compute_jacobian_contribution`, `dPhi_dsigma`, `kappa`, `K_cross`, `dLambda_dsigma`
      (flow Hessian, needed by the algorithmic tangent), `inelastic_strain`, `update`,
      `tangent_contribution`, `compute_work`.
- [ ] Enum value + `configure_from_props` branch in `modular_umat`. Props layout (Doxygen of
      `ModularUMAT::configure_from_props`): `elasticity_type`, elasticity block (convention code
      then constants), `num_mechanisms`, then per mechanism its type code and parameters.
      Extend that Doxygen block.
- [ ] Internal variables declared through `internal_variable_collection`; statev count updated.
- [ ] Energy split contribution (`Wm_r` stored, `Wm_d` dissipated).
- [ ] Finite strain: confirm it goes through the log-strain box unchanged, or state why not.
- [ ] Python dataclass + IntEnum in `python-setup/simcoon/modular.py` (neutral-slot convention).
- [ ] Binding exposure if a new C++ entry point appears.
- [ ] gtest in `test/Libraries/Umat/Modular/`, pytest in `test_core/test_modular*.py`.
- [ ] If it replaces a legacy name: adapter in `legacy_adapters` (id 201) + parity test.
- [ ] Docs: `docs/simulation/modular_python.rst`, `umat_catalog.rst`; example in `examples/`.

## B. New dedicated UMAT kernel

- [ ] Justify against checklist A (why MODUL does not fit).
- [ ] 5-letter name; header under `Umat/{Mechanical,Thermomechanical,Finite}/<Family>/`,
      source twin, both added to `src/CMakeLists.txt`.
- [ ] Standard signature (copy a neighbouring kernel); `start` reset; `DR` co-rotation;
      cumulative work; `DTime <= iota` inactive for rate terms; `tangent_mode` via
      `tangent_assembly`.
- [ ] One row in the registry (`umat_registry.cpp`: kernel per face, finite `umat_convention`
      `kirchhoff` unless it is a plugin, `elastic_stiffness` if it can be a phase of a composite)
      and one `case UmatKernel::x` per face that serves it (`umat_smart.cpp`: `select_umat_M_3D`,
      `select_umat_M_finite`, `call_umat_T`; Python wrapper `umat.cpp`: `launch_umat`, `launch_umat_T`). If it has tensorial state: rotate it with `DR` (the start strain and
      stress arrive already transported); if it can request a smaller increment, set `tnew_dt < 1`.
- [ ] `nprops` / `nstatev` documented in the header and consistent with the code.
- [ ] Tests: `test/Umats/<NAME>/T<NAME>.cpp` (+ `test/CMakeLists.txt`), tangent FD test,
      pytest through `sim.solver.solve` and through `sim.umat` (batched path used by fedoo).
- [ ] Docs: `docs/cpp_api/umat/*.rst`, `docs/simulation/umat_catalog.rst`; example.

## B2. New hyperelastic potential (isochoric-invariant family)

Worked example on `feature/HGO-hyperelastic`: HOLZA (Gasser-Ogden-Holzapfel), the first
anisotropic potential. Follow its diff (`git diff bump/2.1...feature/HGO-hyperelastic`).

- [ ] `HyperPotential` enum value + its props layout comment in `Functions/hyperelastic.hpp`;
      derivative case in `hyper_potential_derivatives` (`hyperelastic.cpp`). Volumetric part
      is shared (`VolumetricPotential`: log-J default, quadratic).
- [ ] Anisotropic potential: fill `dWdI_a_bar` / `dW2dI_aa_bar` (one per fibre family) and
      declare the directions in `hyper_potential_anisotropy`, the single place that knows
      where they sit in props. Directions are in the LOCAL material frame.
- [ ] The framework assumes the potential is additively separable in each invariant: there is
      no cross-derivative slot. A coupled potential (Holzapfel-Ogden myocardium) needs that
      slot added to `hyper_invariants_dW` and `hyper_invariants_response` first.
- [ ] Both the standalone UMAT (`generic_hyper_invariants`, Kirchhoff stress, one statev, exact
      tangent, `Wm = Wm_r`) and the MODUL elasticity block (`elasticity_module`, pushed forward
      with `V_el`) get it for free once the potential is in; `L_` of the block stays the
      isotropic ground state (fibres are unstretched there).
- [ ] Dispatch: a new 5-letter name = one registry row with `finite = UmatKernel::hyper_invariants`
      and `on_F()` conventions (`umat_registry.cpp`); the `case UmatKernel::hyper_invariants` of
      `select_umat_M_finite` and of the wrapper `umat.cpp` already serves it.
- [ ] Python: a frozen dataclass subclassing `_HyperInvariantsElasticity` in `modular.py`
      with `potential` and `potential_params()`; validate parameters in `__post_init__`.
- [ ] Tests, copy the pattern of `test_core/test_hyper_holzapfel.py`: limiting cases that
      collapse to an existing potential, finite-difference of the energy for the stress,
      finite-difference of the stress for the tangent, objectivity (rotate fibres and motion),
      MODUL compositions with plasticity/viscoelasticity/damage, props layout and validation.
- [ ] Docs: the potential block in `docs/simulation/umat_catalog.rst` and
      `modular_python.rst`, with the modelling caveats stated (what is approximate).

## C. New continuum-mechanics function (+ binding)

- [ ] Search `Functions/*.hpp` and `tensor.hpp` first: does it already exist under another
      name or as a `Tensor2/Tensor4` method?
- [ ] Declaration + Doxygen in the `.hpp`; implementation in the `.cpp` twin.
- [ ] Wrapper in `python_wrappers/Libraries/<lib>/<file>.cpp`, registered in
      `python_module.cpp`; batch (`(6,N)` / `(6,6,N)`) form if fedoo will call it.
- [ ] Typed-tensor path if it consumes/produces stress, strain, stiffness or concentration.
- [ ] gtest in `test/Libraries/<lib>/T<file>.cpp`; pytest in `test_core/`.
- [ ] Docs page under `docs/continuum_mechanics/functions/`.

## D. Solver / control / kinematics change

- [ ] Identify the control type (1 small strain, 2 Green-Lagrange/PKII, 3 logarithmic/Kirchhoff,
      4 right stretch U/Biot, 5 full F, 6 displacement gradient) and corate (0 Jaumann,
      1 Green-Naghdi, 2 logarithmic, 3 log_R, 4 Truesdell, 5 log_F) combinations affected.
      Source of truth: `python-setup/simcoon/solver/maps.py`.
- [ ] Failure handling is a step cut through the shared step-cut-or-rethrow helper at the top
      of `solver.cpp`. Reported and not re-verified: repeated cuts can let the increment loop
      index `times(inc)` past its end. Check before touching the loop.
- [ ] Results keys are a public contract (`results.py`): `Strain` = strain integrated with the
      objective rate (log strain, alias `LogStrain`), `GreenLagrange` = E; old archives are
      remapped on load. Additive changes only.
- [ ] Code maps in `python-setup/simcoon/solver/maps.py` stay in sync with C++ constants.
- [ ] Transport: which frame does each quantity live in during the increment? Kernel inputs are
      transported with the current `DR`; control type 3 works in the polar frame; corate 4 keeps
      variance (strain lower-, stress upper-convected). Add a superposed-rigid-rotation and a
      stress-hold-under-spin case to `test_finite_objectivity.py` for any change here.
- [ ] Run the finite-strain regression harness (`finite_strain_framework/scripts/regression_baseline.py
      --compare`, read-only; back up `baseline.json` first, the folder is git-excluded); state
      which rows move and why.
- [ ] Port gallery examples and tutorials that use the touched API.

## E. Python-only API

- [ ] Lives in `python-setup/simcoon/`; exported from `__init__.py` only if public.
- [ ] Orientations are `simcoon.Rotation` objects at the API; degrees only in JSON/dicts.
- [ ] Losses/metrics reuse `simcoon.identify.calc_cost`; estimators are sklearn-compatible
      (`simcoon.ml` itself lives on `feature/ml`, not on every branch).
- [ ] pytest next to the others; doc page under `docs/simulation/`.

## F. Micromechanics

- [ ] Phases in memory: dataclasses `Phase`, `Layer`, `Ellipsoid`, `Cylinder` in
      `solver/micromechanics.py`; concentrations must sum to 1 (checked in the `phases.cpp`
      wrapper); `sub_phase_shape()` (`multiphase.hpp`) is the single name to geometry map.
      Orientations are Euler zxz extrinsic, pinned by `EULER_SEQ` in `rotation.py`.
- [ ] `multiphase.cpp` pins sub-phases to `tangent_continuum`: keep it unless the brief argues otherwise.
- [ ] Concentration tensors use the engineering-Voigt convention, identity = `eye(6)`.
- [ ] Schemes are thin on tests and all-elastic in fixtures: add a plastic-phase regression
      test **before** refactoring a scheme.
