# Changelog

All notable changes to simcoon are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and simcoon uses
[semantic versioning](https://semver.org/). Each pull request adds its entry
under **Unreleased**; the section takes the version number at the release.

## In progress

Known gaps and planned work, not yet in a release. An item moves to
**Unreleased** with the pull request that closes it.

- Migration of the laws to the modular engine (MODUL), state in
  `benchmark/README.md`. Routed through the adapter (code 201): ELISO, ELIST,
  ELORT, EPKCP, EPHIL, EPTRI, EPHAC, EPANI, EPDFA, EPCHG, EPHIN. To do:
  - no MODUL equivalent yet: OGDEN, SNTVE, HYPOO, LLDM0, ZENNK (N >= 2: the
    Kelvin-to-Maxwell map has no closed form), the SMA family, the micromechanics schemes;
  - the thermomechanical dispatch (`umat_T`): `MODUL` has its face (every block, every
    mechanism) and serves EPICP, EPKCP and PRONK through adapters; under the cutting plane
    `MODUL` is 1.3x slower than EPICP_closed on plastic increments (J2: the generic algorithmic
    assembly where the dedicated kernel has the closed radial-return form) and within 10 % of
    EPKCP_closed (Prager) and PRONK_closed; under the closest point it is faster than the
    dedicated kernels (0.9x), both running the generic solver (`benchmark/README.md`).

## Planned for 3.0

Removals and renames scheduled for the next major version (breaking, kept in 2.x).

- The migration message for `tangent_mode=3` / `"closest_point"`: the check
  `tangent_mode in ("closest_point", 3)` of `solve` (`simcoon/solver/core.py`)
  and its C++ counterpart in `kernel_tangent_mode` (`umat_smart.cpp`). The
  value then gets the generic error of an unknown tangent mode; the internal
  kernel code 3 of the closest point is unchanged.
- Possibly rename `ZENER` / `ZENNK` after their rheology: they are the Poynting-Thomson
  (Kelvin) form of the standard linear solid and its generalized Kelvin chain, not the Zener
  (Maxwell) form; the 2.x names stay for compatibility.

## [Unreleased]

## [2.7.1] - 2026-12-04

Fix of the SMA laws with reorientation (SMRDI, SMRDC, SMRAI, SMRAC): the reorientation acts on
martensite only, through a smooth activation of its criterion with the martensitic fraction
(#183). Their response changes from 2.7.0 wherever the stress exceeded `Y_Reo` in the
austenite; the new optional prop `xi_c` (0.05 by default) sets how fast the reorientation
activates. The other laws are unchanged.

### Fixed

- SMA laws with reorientation (SMRDI, SMRDC, SMRAI, SMRAC, mechanical and
  thermomechanical): the reorientation acts on martensite only, through a smooth
  activation of its criterion, `Phi_Reo = g(xi) Prager(sigma_eff) - Y_Reo` with
  `g(xi) = 1 - exp(-xi/xi_c)` at the current martensitic fraction, under both
  integrators. The criterion did not depend on the martensitic fraction, so above Af a
  stress over `Y_Reo` but under the transformation stress made the back strain
  `v^re` flow in pure austenite: no strain, but `v^re` reached its saturation
  `ETRmax` before any transformation and stayed there after the reverse
  transformation. With a stiff saturation penalty (a small `n_lambdaReo`) the local
  solve then failed at every step size. The activation is implicit in `xi` (its slope
  enters the local Jacobian and the algorithmic tangent): the response does not depend
  on the step size, unlike the 1e-3 gate on the start-of-increment fraction it replaces
  (fa33b526). `xi_c` is an optional prop after the reorientation props (SMRDI
  `props[35]`, SMRDC 37, SMRAI 42, SMRAC 44), 0.05 by default (`g = 0.95` at
  `xi = 0.15`): a smaller value activates the reorientation faster, and when the
  martensite appears at a stress well above `Y_Reo` the back strain then saturates in
  a few increments, where the local solve asks for step cuts. A stiff saturation
  penalty still fails in that case: keep `n_lambdaReo` of order 1.

## [2.7.0] - 2026-12-03

Corrections of the finite-strain tangent conversions and of the thermomechanical heat balance,
ahead of fedoo 1.3. **Breaking:** the `Lt_convert` keys `Dsigma*_2_DSDE` now convert a Cauchy
tangent (`J` times their former result); the Kirchhoff conversions have their own `Dtau*` keys,
with the reverse direction (#176, #179). The heat of a thermomechanical increment is taken on
the logarithmic mean temperature, and a start call refuses non-positive densities, heat
capacities and absolute temperatures (#178). The unified SMA laws with `C_M < C_A` refuse a
transformation under a negative dissipation and warn at the start with the admissible stress
(#177). `sim.umat_sizes` gives the minimal number of props and state variables of a law, and a
`props` vector too short for its law is refused before the first kernel call (#180). In C++,
`heat_source_increment` takes both temperatures; the plugin interfaces are unchanged.

### Added

- `sma_dissipation_limit` (C++ and `sim.sma_dissipation_limit(umat_name, props,
  thermomechanical=False)`): `D`, `Y0t` and the admissible Mises stress `sigma_limit` of a unified
  SMA law (SMA*, SMR*) from its props. With `C_M < C_A` the forward and reverse transformation
  lines cross at high stress and the transformation threshold vanishes at `sigma_limit`.
- `umat_start_warnings` (C++ and `sim.umat_start_warnings(umat_name, props,
  thermomechanical=False)`): the warnings a law raises on its props before the first increment,
  the single entry of the start checks of every law. `sim.umat` and `sim.umat_T` raise them as
  `RuntimeWarning` on a start call (once per distinct props column) and `solve` at the beginning
  of a run, so a host code that initialises its points with `start=True` needs no knowledge of
  the law. First check served: the unified SMA laws with `C_M < C_A`.
- `sim.umat_sizes(umat_name, props=None, thermomechanical=False)` (C++ `umat_sizes_of`): the
  minimal number of props and state variables of a law on its mechanical or thermomechanical
  face, `None` where the library cannot tell (UMEXT, UMABA, UMANS, PYEXT, the mean-field
  schemes, the props of MODUL). The counts are declared in the registry (`umat_size` in
  `umat_registry.hpp`); the laws with repeated items (branches of PRONK and ZENNK, terms of
  OGDEN and SWANH, fibre families of HOLZA, surfaces of EPHIN and EPCHG, variants of SMAMO and
  SMAMC) read their number in `props`, and the names served by the modular engine count their
  state variables from it (`modular_required_nstatev`, `legacy_required_nstatev`).

### Changed

- Unified SMA laws (SMADI/SMADC/SMAAI/SMAAC, SMRDI/SMRDC/SMRAI/SMRAC, mechanical and
  thermomechanical) with `C_M < C_A`: a state where a transformation is active
  under a non-positive threshold (negative dissipation) is now refused, where it used to run on.
  Such a state is a trial of the calling solver: `solve` cuts the increment and stops with a
  `RuntimeError` naming the mechanism, the stress and the admissible limit only at the minimal
  increment (`exception_inadmissible_trial` in C++); `sim.umat` and `sim.umat_T` raise
  `sim.StepCut` (ratio 0.5) with the same message, for the host to retry with a smaller increment. `solve`, `sim.umat` and `sim.umat_T` warn (`RuntimeWarning`, through
  `umat_start_warnings`) with the limit at the start. Laws with
  `C_M >= C_A` and paths below the limit are unchanged, bit for bit. No activity threshold:
  a saturated martensite loaded elastically beyond the limit stops too (the bound penalty lets
  `xi` creep there).
- **Breaking: the `Lt_convert` keys `Dsigma_LieDD_2_DSDE`, `DsigmaDe_2_DSDE`,
  `DsigmaDe_JaumannDD_2_DSDE` and `DsigmaDe_GreenNaghdiDD_2_DSDE` now convert a Cauchy
  tangent.** Up to 2.6 the binding sent them to the Kirchhoff relations (no `J` factor)
  under their Cauchy names; they now call the C++ function of their name, and their result
  is `J` times the former one. The Kirchhoff conversions get their own keys,
  `Dtau_LieDD_2_DSDE`, `DtauDe_2_DSDE`, `DtauDe_JaumannDD_2_DSDE` and
  `DtauDe_GreenNaghdiDD_2_DSDE`, which return the former result: a code that converts the
  tangent of `sim.umat` (a Kirchhoff box) must switch to them. The reverse Kirchhoff keys
  `DSDE_2_Dtau_LieDD`, `DSDE_2_Dtau_JaumannDD`, `DSDE_2_Dtau_GreenNaghdiDD` and
  `DSDE_2_Dtau_logarithmicDD` are added, so that a round trip stays on one measure.
  `Lt_convert` has a docstring listing every key and the measure it works on, with a
  warning on the change.
- **Heat of a thermomechanical increment on the logarithmic mean temperature.** The
  thermomechanical laws return `r = Dgamma - T_lm (eta_{n+1} - eta_n)` with
  `T_lm = (T_{n+1} - T_n) / ln(T_{n+1}/T_n)` (`log_mean_temperature`), where they used the end
  temperature `T_{n+1}` (`heat_source_increment`, which now takes both temperatures). The free
  energies, the entropy `eta = rho c_p ln(T/T_init) + alpha:sigma + ...` and the heat capacities
  they give are unchanged: only the temperature that multiplies the entropy increment changes,
  and `T_lm c_0 ln(T_{n+1}/T_n)` is exactly `c_0 (T_{n+1} - T_n)`. A stress-free increment now
  stores `rho c_p DT` whatever its size, so conduction between material points conserves the
  energy (the end-temperature form stored `rho c_p T_{n+1} ln(T_{n+1}/T_n)`, 15 % more on a
  100 K step from 293 K). The adiabatic condition `r = 0` without dissipation is still
  `eta_{n+1} = eta_n`: an adiabatic elastic cycle returns to its initial temperature to round-off,
  and over a closed elastic loop the entropy sums to zero exactly while the heat equals the work
  at second order in the increment. `drdT` carries the derivative of `T_lm` and `Wt`, `Wt_r`,
  `Wt_ir` accumulate `T_lm` times the entropy increments, so `r = DWm_d - DWt` holds as before.
  Results of thermomechanical paths move at first order in the temperature increment
  (1.4e-4 relative on the temperature of the adiabatic plastic test at 50 increments).
- Thermomechanical laws (`sim.umat_T`, the solver with thermomechanical steps): a start call
  checks its thermal inputs (`check_thermal_start`) and raises `ValueError`
  (`std::invalid_argument`) naming the law, the quantity and its value for a density or a heat
  capacity that is not positive (`props[0]`, `props[1]`, and `props[2]` for the unified SMA laws)
  and for a temperature that is not an absolute one (`T <= 0`, `T + DT <= 0`, non-finite). These
  inputs used to run on: `T = -10` gave a finite but wrong heat (-1.745 against -1.910 on ELISO),
  `T = 0` or `T + DT <= 0` a NaN heat next to a finite stress, and `c_p <= 0` a positive `drdT`
  (a negative capacity in the heat equation). After the start call, a temperature that is not
  admissible (`thermal_state_admissible`) is a trial state of the calling solver: the solver cuts
  the increment and `sim.umat_T` raises `sim.StepCut` (ratio 0.5), where the laws returned NaN
  (the unified SMA laws already asked for a step cut). Valid inputs are unchanged, bit for bit.
- A `props` vector too short for its law is refused before the first kernel call, by `solve`,
  `sim.umat` and `sim.umat_T` (`check_props_size`): a `ValueError` naming the law, the number of
  values needed and the number given, where the kernels raised
  `IndexError: Mat::operator(): index out of bounds` or their own message. Valid inputs are
  unchanged.
- Documentation landing page on the microgen model (3MAH/microgen#154): cards
  linking the gallery sections, a first script, install tabs and the 3MAH
  ecosystem, with the shared `sphinx_rtd_theme` style (`docs/_static/custom.css`,
  `sphinx-design`) and the gallery sections in reading order.
- Gallery examples that draw no figure show their key equations as thumbnail,
  rendered with LaTeX at build time (`docs/equation_thumbnails.py`).
- README on the same model: hero image computed with simcoon (`docs/hero.py`,
  also on the documentation landing page), a first script, feature list and the 3MAH
  ecosystem; the FTensor note and the stale documentation build steps are removed.

### Fixed

- Documentation build: the Doxygen fallback of `docs/conf.py` creates its output
  directory; the C++ maths and rotation pages list the functions of the `maths`
  group (breathe cannot resolve grouped free functions by signature, and the
  `random`, `stats` and `solvers` groups did not exist); reStructuredText errors in
  `python_solver.rst`, `SMA_TR.py` and `hyperelastic_umat_identification.py`.
- The conda tab of the documentation landing page names the `set3mah` channel.
- The typed dyadic products (`auto_dyadic`, `sym_dyadic`, `auto_sym_dyadic`) were
  documented twice, in the contimech and the typed-tensor pages; they stay in the latter.
- The MODUL gallery examples no longer write PNG files into `examples/mechanical/`
  (sphinx-gallery captures the figures).
- Local documentation build with an editable install: `docs/conf.py` imports simcoon
  before sphinx-gallery captures stdout, so the rebuild-on-import no longer fails the
  first example.

## [2.6.0] - 2026-11-19

Batch kinematics and rotations for the finite-element loops of fedoo: `G_UdX_to_F` (with
`J = det F`), `rotvec_to_matrix` / `matrix_to_rotvec` and `dR_drotvec` on slice-last batches,
one parallel call with the GIL released; `dexp` / `dexp_inv`, the left Jacobian of SO(3) and
its inverse, for geometrically exact beams. `dR_drotvec` and `Rotation` are exact to rounding
at small angles (#172). No API or ABI break.

### Added

- Batch kinematics and rotation conversions on the slice-last layout, for the finite-element
  loops of fedoo: one parallel call with the GIL released instead of numpy temporaries or
  scipy (#172). `G_UdX_to_F` builds `F = I + G` from the displacement gradient (the inverse of
  `G_UdX`), and with `return_J=True` returns `(F, J)`, `J = det F`; `rotvec_to_matrix` /
  `matrix_to_rotvec` convert (3, N) rotation vectors and (3, 3, N) matrices; `dR_drotvec` takes
  a (3, N) batch (result (3, 3, 3, N)). Measured against scipy at N = 200 000 (macOS arm64,
  4 threads): `matrix_to_rotvec` 105 to 4.9 ms, `rotvec_to_matrix` 11 to 3.0 ms, `F` with `J`
  30 to 1.0 ms. The loops are in the bindings around the single-point functions: the library
  gains no batch entry point.
- `dexp` / `dexp_inv`: the left Jacobian of the exponential map of SO(3),
  `dR R^T = [dexp(w) dw]x`, and its inverse, with series below 0.1 rad (`dexp_inv` raises from
  `|w| = 2 pi - 1e-6` on, where it is singular: wrap the rotation vector to `|w| <= pi`),
  on one rotation vector or a (3, N) batch (#172). The tangent operator of geometrically exact
  beams (curvature, Simo-Reissner).

### Changed

- `dR_drotvec` is `[dexp(w) e_k]x R`: one table of coefficients for `R`, `dexp` and the
  derivative. `Rotation.dR_drotvec` on a batch calls the batch binding instead of a Python
  loop (#172).

### Fixed

- `dR_drotvec` below about 0.1 rad: the coefficients of the derivative lost their digits to
  cancellation (at 1e-9 rad the second-order term was 1e9 instead of 0); below 1e-12 rad it
  returned `[e_k]x`, without the first-order term. Now exact to rounding at every angle (#172).
- `Rotation.from_rotvec` / `as_rotvec` below 1e-12 rad returned the identity / a zero rotation
  vector; only an exact zero does now (#172).

## [2.5.1] - 2026-11-17

Euler angles are read as the intrinsic `ZXZ` sequence of scipy and microgen: orientations given
as angles with `theta != 0` and `psi != phi` move, swap `psi` and `phi` to keep them (see
**Breaking changes**). The Linux conda package builds again (#170).

### Breaking changes

- Euler angles are the intrinsic `ZXZ` sequence, as scipy's `'ZXZ'` and microgen:
  `(psi, theta, phi)` is a rotation of `psi` about z, then `theta` about the new x, then `phi`
  about the new z, `R = R_z(psi) R_x(theta) R_z(phi)`, applied actively (material or
  geometry frame to global frame). `Rotation::from_euler(..., intrinsic = true)`, the
  default, composed the extrinsic product `R_z(phi) R_x(theta) R_z(psi)` (scipy's lowercase
  `'zxz'`), and the Python side followed it (`simcoon.rotation.EULER_SEQ = 'zxz'`, now
  `'ZXZ'`). Every orientation read as Euler angles moves (material, RVE, ellipsoid, cylinder,
  layer and section orientations, JSON files, `solve(orientation=...)`, `L_eff`) unless
  `theta = 0` or `psi = phi`. **Migration**: swap `psi` and `phi` in material and phase files
  written for simcoon 2.5 or earlier; `(psi, theta, phi)` then becomes `(phi, theta, psi)`,
  the same orientation (`L_eff` of a layered RVE identical to the bit). An orientation given
  as a `simcoon.Rotation` does not move. `scripts/legacy_to_json.py` swaps the angles of the
  legacy files it converts. `as_euler(conv, intrinsic = true)` returns the intrinsic angles
  (it returned the extrinsic ones, and its extrinsic branch was wrong); the `"user"`
  convention follows the same rule.

### Fixed

- Linux conda package: the build passes the binutils to CMake with their full path. Since
  `gcc_linux-64` / `gxx_linux-64` 16.2.0 build 3, the compiler activation names them without a
  path (`CMAKE_AR=x86_64-conda-linux-gnu-ar`), CMake looked for them in the source directory
  and the 2.5.0 Linux conda build failed at the first static library (`libdylib.a`).

## [2.5.0] - 2026-11-17

The unified SMA laws integrate with the closest point by default, with `ncp="min"` /
`"active_set"` and a common cutting plane for SMA* and SMR* (#164, #165). The yield criteria
evaluate once through `CriterionResponse` (#166), the hyperelastic names and EPJCK run on the
modular engine (#159, #163), the external plugins run under finite strain (#160), the mean-field
schemes are served by name (#162), and Fastor is no longer a dependency (#158). Performance:
isotropic hyperelastic MODUL laws -26 to -29 % from the 6x6 box operator, NEOHI -42 % with the
hybrid `eig_sym_3x3` (#167), fewer temporaries on the MODUL plasticity path and `small_lu` for
the condensed stress states (#168). Breaking: the SMA default integrator (results move) and the
ABI of `state_variables` / `solver_params` (rebuild plugins): see **Breaking changes**.

### Breaking changes

- The unified SMA laws (SMADI/SMADC/SMAAI/SMAAC, SMRDI/SMRDC/SMRAI/SMRAC, mechanical and
  thermomechanical) integrate with the closest point by default: `integrator` takes `"default"`,
  the law's own (closest point for those laws, cutting plane for every other one), and that is
  the new default of `simcoon.solver.solve`, `sim.umat` and `sim.umat_T`.
  `integrator="cutting_plane"` gives the cutting plane back. The default is resolved in one
  place, `kernel_tangent_mode(integrator, tangent_mode, umat_name)` (`integrator_default`,
  `kernel_defaults_closest_point`), for every entry: the C++ solver (`solver_params::integrator`)
  and the dispatch of a state (`state_variables::integrator`, micromechanics phases included)
  take `integrator_default` unless set, and the dispatch folds it with `tangent_mode`, now a
  tangent choice (a closest-point kernel code 3 to 5 set directly passes as given). The SMA
  results move: the closest point is the more accurate update at a given increment (superelastic
  SMADI loop, error against a 4000-increment reference: 0.073 / 0.024 / 0.0026 MPa at 10 / 40 /
  400 increments, against 0.13 / 0.094 / 0.014 for the former cutting plane; `SMA_TR` example at
  10 degC, 200 increments per step: 12 MPa against 86 MPa). Cost, superelastic SMADI loop:
  2.3 to 2.8 times the cutting plane at 40 and 400 increments (24.8 against 9.1 ms at 400),
  faster where the cutting plane cuts its steps (320 K, 10 increments: 1.1 against 9.1 ms).
  `ncp="min"` / `"active_set"` run on those laws by default. ABI: `state_variables` and `solver_params` gain the `integrator` member
  (rebuild code that links them).
- EPJCK runs the modular engine on its mechanical faces (`legacy_adapters.cpp`): a new isotropic
  hardening block, `JohnsonCookHardening` (`IsoHardType::JOHNSON_COOK`, props `B, n, C, pdot0, m,
  T_ref, T_melt`, `sigma_Y` = the A of the law), the rate- and temperature-dependent member of
  the hardening family. `IsotropicHardening` gains `rate_dependent()`, `set_yield_stress()`,
  `set_increment()`, `R_rate()` (R and its derivatives in p and in Delta p of the implicit rate),
  `stored_force()` and `multiplier_predictor()`; `StrainMechanism` gains `set_increment()` and
  `predict_multipliers()` (the cutting plane starts past the kink of a clamped rate factor, as
  the kernel does); the plasticity mechanism carries a `pdot` variable after its back strains
  when the hardening is rate dependent, so the statev layout and meaning of EPJCK are unchanged
  (`[T_init, p, EP, pdot]`, 9). The same regularizations as the kernel: the adapter reproduces
  `EPJCK_closed` to 3e-14 on stress, statev, Wm and 3e-15 on the tangent at 10 s, 1 s, 1e-3 s
  and 1e-5 s loading times (uniaxial tension to 10 %, 100 increments), and to 3e-16 on a
  2000-point batch; the modular closest point lands on the cutting-plane state to 4e-12. Speed
  1.80 us/pt against 1.46 for the kernel (the generic assembly). `EPJCK_closed` keeps the
  dedicated kernels; the thermomechanical face of EPJCK stays the dedicated kernel under both
  names (the hardening entropy of a rate- and temperature-dependent yield stress has no modular
  hook yet: `MODUL_T` refuses a `JohnsonCookHardening` block). Python: `JohnsonCookHardening`,
  `Plasticity.nstatev` counts `pdot`; benchmark family `EPJCK` (`EPJCK_closed` vs the block).
- The invariant-based hyperelastic names NEOHC, NEOHI, MOORI, YEOHH, ISHAH, GETHH, SWANH and
  HOLZA run the `HYPER_INVARIANTS` block of the modular engine through a props adapter
  (`legacy_adapters.cpp`: the same potential, the same props; NEOHI is the Neo-Hookean potential
  with `mu = E/2(1+nu)`, `kappa = E/3(1-2nu)` and the quadratic `U(J)`). They are now potentials of
  the logarithmic strain, served under corate 3 (log_R) and the total formulation only, as `MODUL`
  (the solver refuses the other corates by name; `sim.umat` is indifferent, the caller supplies
  the increment); their material tangent comes from the box. `NEOHC_closed` and `NEOHI_closed`
  keep the kernels built on F (every corate, native dS/dE). Results under corate 3 move at
  round-off (stress, tangent and Wm within 8e-15 of the kernels built on F on random F, 30 points);
  HOLZA runs in the material frame, so a one-increment finite rotation differs by the log_R
  rotation increment (1e-5 at 0.37 rad, converging with the increment; identical to 1e-15 without
  rotation). C++: `umat_legacy_modular` takes the kinematic form (default rate) and the finite
  dispatch forwards the total form to the adapters, under which the hyperelastic block returns
  the stress dual to `H`; `adapter_is_hyperelastic(name)`. The `testBin/Umats/HYPER` reference case
  runs under `logarithmic_R`; `examples/hyperelasticity/HYPER_umat.py`, `benchmark/benchmark_solver.py`
  and the solver tables of `benchmark/dump_results.py` under corate 3 (the dumps move by 3e-14 on
  `benchmark/NEOHC`, bit-identical elsewhere).
- Fastor is no longer a dependency: nothing is fetched at build time besides `dylib`, and the
  installed headers compile with Armadillo alone (a plugin built against them no longer needs
  `-isystem <build>/_deps/fastor-src`). C++ API: `tensor2::fastor()`, `tensor4::fastor()` and the
  header `fastor_bridge.hpp` (`arma_to_fastor2`, `voigt_to_fastor4`, `mandel_to_fastor4`,
  `push_forward_4` and their inverses) are removed. The Python API is unchanged.

### Added

- The mean-field schemes by name: `MoriTanaka` (MIMTN), `SelfConsistent` (MISCN), `Homogeneous`
  (MIHEN) and `PeriodicLayers` (MIPLN) in `simcoon.solver.micromechanics` carry the numerical
  options of a scheme as keyword-only fields (`closed_form`, `rule="gauss" | "half_sphere"`,
  `start="mori_tanaka" | "homogeneous"`, `anderson`, `rtol`), checked at construction, and
  build the exact props slots `multiphase.hpp` reads (the trailing defaults omitted, as a
  hand-written list): the results are bit-identical to the list form. A scheme stands for the
  `(umat_name, props)` pair in `solve` and `sim.L_eff`, and as the `props` of a sub-phase that
  is itself a mean-field model (nested schemes), which names it; `MeanFieldScheme.from_props`
  reads one back from a JSON material. No C++ change; the slot table stays the single source
  of truth in the catalog and `multiphase.hpp`.
- `integrator="closest_point"` serves every tangent choice: `tangent_mode="continuum"` is the
  rate operator of the converged backward-Euler state (the continuum assembly on its
  ingredients: equal to the cutting plane's continuum operator on a radial return, where both
  land on the same state, away from the exact operator on any plastic step), `"none"` the
  elastic operator, `"algorithmic"` the exact operator as before. Kernel codes 4 and 5 next to
  3 (`parameter.hpp`: `integrates_closest_point`, `tangent_choice_of`), `cpp_tangent()` in
  `return_mapping.hpp`; the plasticity, Chaboche, kinematic and SMA kernels and `MODUL` read the
  choice.
- `ncp="active_set"`, measured against Fischer-Burmeister and `min` under both integrators (UMAT
  catalog, `ncp`): the min step on every row, coupled surfaces solved together on their active
  set, the same fallback. The same root under the closest point (within 4e-10); under the
  cutting plane another iteration path on coupled surfaces (4e-4 on a two-surface plastic
  composition). `NCPMethod` code 2, `ncp_is_semismooth`, `ncp_step` carries the step.
- The unified SMA laws (SMADI/SMADC/SMAAI/SMAAC, SMRDI/SMRDC/SMRAI/SMRAC, both faces) read `ncp`
  under the closest point, their default (`ReturnMappingControl::ncp`). Their cutting plane keeps
  Fischer-Burmeister and refuses `min` / `active_set` (`sma_ncp_method`): a semi-smooth step
  sends a multiplier back to zero, which the cutting plane cannot undo since it adds the
  transformation strain of every iterate (measured state gap up to 1.3e-2). Measured on the
  `SMA_T` and `SMA_TR` materials under the closest point: the active set is up to 6 times faster
  on transformation-dominated paths (SMRAI superelastic, 41.0 -> 6.8 ms at 50 increments per
  step) and 1.1 to 3.3 times slower on reorientation-dominated ones; `min` keeps the
  Fischer-Burmeister step on the coupled rows. Fischer-Burmeister stays the default (Kiefer,
  Bartel and Menzel 2012). ABI: `umat_sma_unified_T`, `umat_sma_unified_TR` and
  `umat_sma_unified_T_T` take a trailing `const int &ncp = 0`, source compatible; their symbols
  change (rebuild code that links them).
- Thermomechanical SMR* laws (SMRDI/SMRDC/SMRAI/SMRAC under `umat_T` and thermomechanical blocks):
  `umat_sma_unified_TR_T`, props `rho, c_p^A, c_p^M` then the SMR* props, the 30 statev of the
  mechanical law. The reorientation does not depend on the temperature (no
  entropy term). A full kernel, as every thermomechanical law: its mechanical part is the one of
  `umat_sma_unified_TR` (the stress and state of `sim.umat_T` are those of `sim.umat`, bit for
  bit), its thermal part the one of `umat_sma_unified_T_T` with the reorientation row.
- `integrator="closest_point"` on the thermomechanical SMA laws (SMA*, SMR*): the closest point of
  the mechanical kernels, in each thermomechanical kernel, whose thermal face is the exact
  derivative of the update with the algorithmic operator (`dSdE`, `dSdT`, `drdE`, `drdT` within
  1e-8 of finite differences, reorientation included: the turning of the flows enters the
  dissipation derivatives).
- The four unified SMA kernels (`umat_sma_unified_T`, `umat_sma_unified_TR` and their `_T` twins)
  are self-contained, as the other laws: each reads its props, runs its local solve under both
  integrators and forms its tangent, works and heat. The constitutive functions they share (forward
  flow `sma_transformation_flow`, hardening `sma_hardening`, complementarity check `sma_ncp_method`)
  are in `Continuum_mechanics/Functions/sma.hpp`.
- The In-progress bullet on fedoo was stale: fedoo forwards `ncp` and `integrator` since its
  commit f7f195a0. fedoo PR #81 forwards `integrator` only when given (`integrator=None`, its new
  default), so a fedoo law gets the default of the law (the closest point for the unified SMA
  laws from 2.5), and accepts the `_closed` names; its tests run with simcoon 2.4 and 2.5.
- The external plugins run under finite strain (NLGEOM), with no change to the plugin API: the
  finite dispatch serves UMEXT, UMABA and UMANS as log-strain boxes in the material frame. UMEXT
  follows the simcoon convention exactly like PYEXT and the built-in kernels (logarithmic strain in,
  Kirchhoff stress and box tangent out: a small-strain plugin runs unchanged; the elastic test plugin
  is ELISO to round-off). The host plugins keep their conventions (`StressMeasure::cauchy`, now
  complete on both sides of the box): the Cauchy start stress `tau_n / J_n` in, the Cauchy stress and
  the host Jacobian out, converted to the route (`tau = J sigma`; Abaqus DDSDDE in the Jaumann rate,
  Ansys dsdePl in the Green-Naghdi rate with its `sigma (x) I` term added, both mapped through dS/dE to
  the box of the solver's corate; the hosts' symmetric Jacobians give the symmetric part of the
  exact tangent). The host work trapezoid is replaced by the Kirchhoff one. Corates 0 to 3 are
  served, the total formulation for UMEXT; corates 4 and 5 are refused (no declared statev layout);
  `sim.umat` still refuses the plugins. The sample `UMAT_ABAQUS_ELASTIC.f` now returns the NLGEOM
  Jacobian (`sigma (x) I` term). Tests: the three plugins against ELISO (UMEXT bit-identical, host
  Cauchy stress = `C : e` to 1e-9), the converted host tangent against central differences, a rigid
  spin, the admission; `test_external_plugins_refused_under_finite_strain` is gone.

### Changed

- Modular engine: fewer dynamic temporaries on the plasticity path. `PlasticityMechanism`
  keeps its flow direction and `L n` in fixed-size storage, and `ModularUMAT` reuses one
  constraint buffer per mechanism. Fixed-size returns: `YieldCriterion::flow_hessian`
  (`mat::fixed<6,6>`), `PlasticityMechanism::total_backstress_voigt`,
  `KinematicHardening::backstress_voigt` and `InternalVariable::delta_vec`
  (`vec::fixed<6>`). Source compatible (they convert to `arma::mat` / `arma::vec`); the ABI
  of these classes changes. Results bit-identical.
- The condensed stress states (`ndi < 3`: truss, beams, plane stress) solve their free block
  with the fixed-size `small_lu` instead of a LAPACK `solve` (the local Newton step and the
  condensation of `Lt` and of the thermomechanical derivatives). Condensed results move at
  round-off (within 7e-16); the 3D dumps are bit-identical. A singular block still reports
  as before (step cut in the Newton step, exception in the condensation).
- The yield criteria evaluate a criterion once: `CriterionResponse` (value, gradient, Hessian,
  fixed size) and one response function per criterion (`Mises_stress_response`,
  `Tresca_stress_response`, `Eq_stress_P_response`, `Drucker_stress_response`,
  `Drucker_ani_stress_response`); the scalar functions return one member, the modular
  `YieldCriterion` and the SMA kernels call the responses. SMADI -14 %, SMRAI -22 %.
- Energy split of the unified SMA laws (SMA*, SMR*, both faces): the work of the bound penalties of
  the martensite fraction and of the reorientation back stress `(1 + lambda_Reo) X` is recoverable
  (`Wm_r`), like the transformation hardening, and no longer counted as dissipation (`Wm_d`).
  The penalties enter the transformation forces; the back strain of the reorientation carries
  the force `A_Reo = -(1 + lambda_Reo) X`, whose work enters as the back stresses of EPCHA do, with
  its exact sensitivities (the
  thermomechanical closest point stays the exact derivative of the update: `drdE`, `drdT` within
  1e-9 of finite differences at the bound of xi and under reorientation). Stress and state of
  the mechanical face are unchanged, bit for bit; `Wm_r` and `Wm_d` move (SMR* reorientation
  increments: `Wm_d` 0.072 -> 0.014, `Wm_r` -0.050 -> +0.008 on a shear increment), and `Wm_d` no
  longer decreases on a converged update (it fell by up to 0.3 per increment on a tension,
  unloading, shear and unloading cycle of SMRDI; the cutting plane can still commit an
  unconverged iterate). The heat source of the thermomechanical laws is lower by the recovered
  work, so a coupled run moves (`thermomechanical/SMA_T` example: temperature within 0.06 K,
  stress within 0.47 MPa).
- The cutting plane of SMR* commits its last iterate when it does not converge, as SMA* does; the
  sub-step request stays for the closest point (all SMA laws). Measured on 20 coarse SMR*
  reorientation paths: unchanged (it never triggered there).
- One cutting plane for the unified SMA laws (SMA* and SMR*, both faces, `integrator="cutting_plane"`):
  the transformation hardening is evaluated at the state of the iterate before the multipliers
  (SMA* used the previous iterate's), the iterate is taken back and the step halved (up to 5
  times) when the Fischer-Burmeister residual more than doubles, and the martensite fraction
  enters the hardening clamped to [0, 1] with zero slope outside (`sma_hardening`, `Functions/sma.hpp`;
  the former slope of 1e12 froze the fraction out of bounds and an unconverged loop could commit
  up to 3; the hardening functions of the mechanical and thermomechanical kernels, which extrapolated
  differently out of bounds, are one, and the typo `0.5*a1 - 1 + a3` of the mechanical one below
  xi = 0 is gone). SMR* without reorientation now agrees with SMA* to round-off (it was 0.19 to 0.25 MPa apart). Measured
  against a 4000-increment closest-point reference: SMR* paths as accurate as before or better,
  two coarse reorientation paths that aborted now converge, coarse SMA* paths more robust (353 K,
  2 increments: 1.29 -> 6e-3 relative), but fine-increment SMA* accuracy about 3 times lower
  (superelastic loop at 40 increments: 0.094 -> 0.29 MPa): the former ordering compensated the
  path error of SMA* by chance, and widened SMR*'s by up to 50 times. On a coarse SMADI cycle through
  the bounds of xi (tension to 7 %, unloading, shear, unloading; 60 increments per step) the former
  scheme ran to the end 845 MPa away from the converged answer, with xi up to 1.002; the new one
  stops (status 1) where its local loop diverges, 14 MPa away until then (120 increments: both
  run). The closest point, now the default of those laws, is the accurate integrator.
- The transports of `tensor4` (`push_forward`, `pull_back`, the corotational overload) are the
  Mandel congruence `Q C Q^T`, `Q` the 6x6 matrix of `X -> K X K^T` for the kernel `K` (`F` or
  `F^-T` by type): the same congruence as `rotate`, exact for a tensor with both minor
  symmetries, instead of a 3x3x3x3 four-pass contraction and two layout conversions. Results move
  at round-off (`Tensor4.push_forward` and `pull_back`; the solver dumps are bit-identical: the
  solver never went through this path); the `tensor4` object holds no mutable cache any more
  and its const methods are thread-safe.
- `DtauDe_JaumannDD_2_DSDE` and `DtauDe_GreenNaghdiDD_2_DSDE` (corates 0, 1 and 5 of
  `DtauDe_corate_2_DSDE`) read the symmetric part of the stress on one path, the Voigt entries;
  the full-index branch kept for a stress asymmetric at round-off is gone (a symmetric stress is
  bit-identical).
- `dyadic` is the outer product of the two Voigt vectors (symmetric parts) and `dinvSdSsym` the
  negated `auto_sym_dyadic_operator` of the inverse, both bit-identical on symmetric inputs. The
  index forms of every rewritten product stay in the Doxygen contracts and in the tensor page of
  the manual (*Transport in index and Mandel notation*).
- `Dtau_LieDD_2_DtauDe_stretch` (the isotropic hyperelastic block of MODUL) builds its box
  tangent as one 6x6 operator on the dyads `sym(n_a x n_b)` of the eigenbasis, the stress terms
  through its eigenvalues (coaxial), instead of six spectral congruences; the block keeps its
  kinematics in fixed-size storage. Tangents move at round-off, stresses are bit-identical.
- `eig_sym_3x3` solves with the deviatoric closed form of Scherzinger and Dohrmann (2008) and
  keeps cyclic Jacobi for the matrices with at most one nonzero off-diagonal entry (diagonal
  still exact) and when the smallest eigenvalue is below 1e-2 of the largest (relative accuracy
  of the small eigenvalues of a stiff SPD matrix). The finite-strain kinematics move at
  round-off; the uniaxial and plane-shear paths are bit-identical.
- Rounding policy, unchanged: results may move at the round-off level, the gate is
  `dump_results.py compare --rtol 1e-11` (heat tables judged against their stored scale), the
  zero-tolerance pass stays available to pin a defect. `mul6`/`mul66` keep their fixed order:
  they replace the BLAS, they do not imitate it.

### Fixed

- The quadratic-form criteria (Hill, DFA, Ani, anisotropic Drucker) returned NaN for a
  near-hydrostatic stress (form rounded below zero): the value is zero there, the gradient and the
  Hessian vanish below `iota` (previously a stress of norm below `iota` returned zero). This removes
  forced step cuts during stress-free cooling with SMRAI.
- `dDrucker_ani_stress` for `n >= 10` returned the von Mises direction: it returns the DFA gradient.
  The anisotropic Drucker with K > 0 returned NaN under a hydrostatic stress: it reduces to DFA.
- A `SyntaxWarning` at import (`tensor.py`): a LaTeX docstring of `Tensor4` had an invalid `\m`
  escape.

## [2.4.0] - 2026-11-12

The modular engine (`MODUL`) gains its thermomechanical face and the finite-strain
thermomechanical route (#155), and becomes the default kernel of EPICP, EPCHA, PRONK and ZENER
(the dedicated kernels stay under `NAME_closed`). One registry of the law names replaces the
hand-kept dispatch tables (#156), the kernels take their natural fixed-size form with results at
round-off (#154), and the closest point gets by-reference callbacks and `ncp="min"` (#157).
Breaking at the C++ API only (closest-point callbacks, three removed accessors, convention
types moved to `umat_registry.hpp`): see **Breaking changes**.

### Breaking changes

- C++ API of the closest-point solver (`return_mapping.hpp`): the row callbacks of
  `ReturnMechanism` (`dPhi_dsigma`, `Lambda`, `dLambda_dsigma`) and the hooks `K` and
  `flow_state_coupling` of `ReturnStateHooks` write into buffers the solver owns (a 6, a 6x6,
  the NxN block, the 6xN state chain, sized once per call) instead of returning a `vec`, a
  `mat` or a `std::vector<vec>` by value. `Phi`, `update_state`, `elastic_response` and the
  single-mechanism overload are unchanged.
- One registry of the law names (`umat_registry.hpp`, `umat_registry()`: for each name the kernel
  of each face of the dispatch as a `UmatKernel`, its finite-strain `umat_convention`, the
  condensed stress states `sim.umat` has validated and the elastic stiffness of `L_eff`)
  replaces the seven tables that were kept by hand: the three name-to-id maps of the dispatch,
  the convention table, the capability sets of the closest point, `ncp` and the total form, the
  `L_eff` map and the two of the Python wrapper. The dispatch switches read the kernel, never an
  integer code; a row without its `case` is a thrown `std::logic_error`. C++ API: `finite_umat_names()`,
  `small_strain_umat_names()` and `thermo_umat_id()` are removed (`umat_entry_of(name)` answers
  all three), `StressMeasure`, `StatevTensor` and `umat_convention` move to `umat_registry.hpp`
  (included by `umat_smart.hpp`), `sub_phase_shape` and `get_L_elastic` read the registry.
  Results are bit-identical; the names, props and ids of the Python API are unchanged.
- The modular engine is the default for every legacy name: EPICP, EPCHA and PRONK (mechanical)
  and EPICP, EPKCP and PRONK (thermomechanical) are served by the modular adapters (code 201,
  `legacy_adapters.cpp`, the thermomechanical face through `umat_legacy_modular_T`), as EPKCP
  and the Hill/Chaboche families already were. The dedicated closed-form kernels answer the
  `_closed` names (`EPICP_closed`, `EPCHA_closed`, `PRONK_closed`; `EPKCP_closed` on the
  thermomechanical face) on every route (solver, `sim.umat` / `sim.umat_T`, Abaqus `CMNAME`,
  which is now read whole up to its first blank, `_R` excluded, the `_closed` suffix in any
  case; a token outside the name tables that does not end with `_closed`, `EPICP_STEEL`, falls
  back to its first five letters with one warning per name). Results of EPICP and PRONK move at the solver tolerance (parity 1e-10 to 1e-11), those
  of EPCHA at round-off as well (same cutting plane; the `testBin/Umats/EPCHA` reference is
  replayed by both). The modular statev layouts replace the dedicated ones:
  EPICP slot for slot (`[T_init, p, EP]`), EPCHA `[T_init, p, EP, a_1, a_2]` (20, no stored
  back stress or `H_p`), PRONK `[T_init, (v_i, EV_i) x N]` (1 + 7N, no total viscous strain).
  EPICP and EPCHA keep the corate coverage their kernels had, 0 to 5 (layouts declared for
  4/5); EPCHA under Truesdell is no longer refused (the modular composition stores the
  back-strains only); PRONK joins the finite-strain route (corates 4/5 refused: no declared
  layout). The `MODUL` guard (corate 3 or the total form) stays on the `MODUL` name.
- The tangent assembly (`tangent_assembly.hpp`) takes its per-mechanism quantities as matrices:
  `kappa_j` and `dPhidsigma_l` are `6 x N` (one column per mechanism / criterion), the flow
  Hessians `6 x 6N` (column blocks), `HessianProvider` returns that matrix and
  `ContinuumTangent::P_epsilon` is `6 x N` (`P_epsilon.col(l)` where `P_epsilon[l]` was read);
  `ReturnMappingResult` carries the same forms. The single-mechanism overloads are unchanged (a
  `vec` is a `6 x 1` matrix for the N-form). `StrainMechanism::dPhi_dsigma` / `kappa` return a
  `const arma::mat&` (`6 x N`, engineering Voigt) instead of `std::vector<tensor2>`,
  `dLambda_dsigma` a `const arma::mat*` (`6 x 6N`) instead of `std::vector<tensor4>`,
  `inelastic_strain` a `const arma::vec&`, and `dissipation_sensitivity` takes `P_epsilon` as a
  `6 x k` matrix. `KinematicHardening::compute_backstresses` fills a `6 x n` matrix (one column
  per branch, stress Voigt) instead of `std::vector<tensor2>`, and `hardening_modulus`, `update`,
  `refresh_state` take the flow normal as an engineering strain Voigt `vec` instead of a
  strain-typed `tensor2` (the `tensor2` conveniences `total_backstress` and
  `hardening_modulus(n, ivc)` stay). A plugin or a test that wrote the vector or tensor forms
  adapts with `.col()` / `.cols()` / `.voigt()`.
- `sigma_in` and `sigma_in_start` are removed from `state_variables_M` and `state_variables_T`
  (members, the long constructors and `update`, which lose two arguments), from the legacy
  `umat_external` declaration and from the plugin example: no kernel wrote them and nothing read
  them (the solver block that built `sigma_in_red` without using it is removed too). The plugin
  entry points (`umat_plugin_ext_api`, UMABA, UMANS) never carried them.
- The thermal derivatives have one shape: `dSdT` and `drdE` are `vec::fixed<6>` members of
  `state_variables_T` and `arma::vec &` arguments of the ten `_T` kernels, of `heat_source_increment`,
  `condense_tangent_T`, `abaqus2smart_T` / `smart2abaqus_T` and `external_umat_T`; `drdT` is a
  `double`. They were `mat` of shape 1x6, 6x1 or 1x1 depending on the writer, vectorised and reshaped
  at every crossing. Results are bit-identical; `sim.umat_T` and the solver results keep their
  array shapes.
- The hyperelastic block of `MODUL` reads one more prop, the entropic fraction `omega`, after
  `alpha`: `[potential, n_params, params..., alpha, omega]` (`ElasticityModule::props_count`
  is `4 + n_params`). The Python blocks write it (`omega=0.` by default, results bit-identical);
  a hand-written stream must append the slot.

### Added

- `sim.umat_T` takes `ncp` (the thermomechanical face of `MODUL` and its adapters read it, as
  the solver's thermomechanical blocks now do); `benchmark/dump_results.py batch_T`.
- The Abaqus bridges (`umat_singleM`, `umat_singleT`) run the finite route for every `(NDI, NSHR)`
  under NLGEOM: a condensed state (plane stress, shells, beams, trusses) solves its free
  stretches from the strain it keeps in STATEV (`condensed_F`, moved from the Python wrapper
  into `condensed_state.hpp`; `abaqus2smart_finite` takes the condensed state,
  `finite_box_strain_end`), a Newton on the free components of the box strain increment around
  the 3D finite dispatch (`run_umat_M` / `run_umat_T`); the host's `F33` is a placeholder. It
  used to fall back to the corotational small-strain route silently. Checked against the 3D point
  run at the solved thickness stretch (stress-free there, in-plane stress and `RPL` to 1e-8).
- The thermomechanical face of `MODUL` (`umat_modular_T`, dispatch id 200, `ModularUMAT::run_T`):
  the name `MODUL` with the props `[rho, c_p, stream]` serves the thermomechanical blocks of
  the solver, `sim.umat_T` and the Abaqus `umat_singleT`, under small and finite strain (both
  forms), every tangent mode, the closest-point integrator and `ncp="min"`. The heat of the
  increment and its derivatives are written once on the mechanisms (the entropy
  `c_0 ln(T/T_0) + alpha : sigma`, the dissipation of the increment and
  `StrainMechanism::dissipation_sensitivity`), so a composition equivalent to `EPICP` or
  `EPKCP` is that kernel to round-off (stress, temperature, the four works, `Wt`), and a
  Maxwell composition is `PRONK` (`ViscoelasticMechanism::dissipation_sensitivity`, exact:
  linear branches). `ZENER` is the one-branch Maxwell composition with the mapped branch
  (`X_1^M = X_0^2/(X_0 + X_1)`, `eta^M = eta^K X_0^2/(X_0 + X_1)^2` per isotropic mode), to
  1e-10. A damage mechanism dissipates the trapezoid `1/2 (Y_n + Y_n+1) dD` on its driving
  force, its heat derivatives on the effective stress (`D'(Y)` of the committed state; exact
  against finite differences, alone and on top of plasticity). A hyperelastic block carries
  its temperature dependence through its new `omega` slot, `psi = (1 - omega + omega
  theta/theta_0) W_iso + U(J)`: `omega = 0` (default) is energetic thermoelasticity, the limit of
  the linear blocks; `omega = 1` the entropic elasticity of a rubber (Gough-Joule heating,
  thermoelastic inversion at `lambda - 1 = alpha theta_0`, reproduced), the volumetric term
  energetic, the heat capacity at fixed deformation `c_0` (`hyper_potential_energy` gives the
  value of every isochoric potential). Serves every block and every mechanism, `omega != 0`
  composed with mechanisms included: the entropy carries `-W_iso(H_e)/theta_0` on the elastic
  strain `H_e = eps - eps_in - alpha dtheta`, its derivatives through the chain `dH_e = L^-1
  (dsigma_eff - (omega/theta_0) T_iso dtheta)` on the tangents of the effective stress (exact
  against finite differences with plasticity, viscoelasticity and damage).

### Changed

- `ncp="min"` under `integrator="closest_point"`: the closest point takes the min step (with its
  Fischer-Burmeister fallback) on its reduced Newton system, for every composition the modular
  engine serves and for `EPICP_closed`, Armstrong-Frederick back stresses included: one
  backward-Euler system, the same root as Fischer-Burmeister. Measured on a coarse
  non-proportional path (tension then shear, 5 and 20 increments): 1.5e-10 to 4e-10 relative
  between the two steps for AF, Prager, J2 and EPICP_closed, where the cutting plane with
  Fischer-Burmeister sits 1.3e-2 to 3.8e-2 from the closest point for AF. The refusal of
  `ncp="min"` with an Armstrong-Frederick back stress stays under the cutting plane (it is
  raised by `ModularUMAT::run` now, not `set_ncp`); the closest-point refusal of `ncp="min"`
  is lifted (`check_ncp_serves` loses its `tangent_mode` argument). The Fischer-Burmeister
  path is bit for bit. Measured on a batch of 997 points under the closest point (`sim.umat`,
  one thread, six increments): MODUL with an Armstrong-Frederick back stress 34.0 to 25.5 ms
  (-25 %), EPICP_closed 23.6 to 18.7 ms (-21 %), the two returns 4e-11 apart.
- `benchmark/dump_results.py` stores a reference scale with the heat tables: `r_scale` for each
  thermomechanical batch increment and `Q_scale` / `r_scale` for each solver history,
  `|dWm_d| + |dWt| + |r|` per increment, the works the heat is a difference of; `compare`
  judges `Q` and `r` against it when both dumps carry it, so the gate of the rounding policy is
  `--rtol 1e-11` alone (`--field-rtol` stays for a table without a scale).
- `ZENER` runs the modular engine (adapter `translate_ZENER`, `legacy_adapters.cpp`) on every
  face: the Kelvin unit in series with the spring becomes one Maxwell branch, per isotropic mode
  `X_M = X_0^2/(X_0 + X_1)`, `eta_M = eta_K X_0^2/(X_0 + X_1)^2` (`simcoon.modular.zener_as_maxwell`
  gives the branch). The dedicated Kelvin kernel answers `ZENER_closed` (mechanical and
  thermomechanical). Same instantaneous and long-term moduli and relaxation time: the response
  moves at the round-off of the two inverses (measured 5e-15 relative on the relaxation path of
  `PRONK_path.json`, below 1e-10 on the thermomechanical face, works and heat included). The statev layout keeps its count
  (8) but `EV` (statev 2..7) is the Maxwell branch strain, not the Kelvin viscous strain of
  `ZENER_closed`; `ZENER` gains the finite-strain route (log_R and the total form, as PRONK).
  `bench_legacy_vs_modular.py` times the pair.
- Speed of the closest point, bit for bit: the solver keeps one fixed-size scratch per row
  (gradient, flow, `kappa`, state chain, `M^-1 kappa`, `dLambda/dsigma`) and the callbacks
  write into it; no temporary, no `std::vector<vec>`, no `zeros(N, N)` per iteration. Measured
  on the `sim.umat` / `sim.umat_T` loops of `benchmark/README.md` (2000 points, 1 thread,
  median per plastic increment): EPICP_closed 4.92 to 4.23 us (-14 %, thermomechanical -15 %), MODUL
  J2 4.85 to 3.71 us (-24 %, -16 %), EPKCP_closed thermomechanical -9 %, MODUL Prager -15 % /
  -11 %, MODUL hyperelastic + J2 -11 % / -8 %. The MODUL/EPICP_closed ratio under the closest
  point is now 0.88 (mechanical) and 0.96 (thermomechanical).
- The `I_2` terms of the isochoric hyperelastic response (`isochoric_invariants`,
  `tau_iso_hyper_invariants`, `L_iso_hyper_invariants`, hence every invariant-based kernel and
  the hyperelastic block of `MODUL`) are evaluated in their cofactor form,
  `I_1 dev(b_bar) - dev(b_bar^2) = -dev(cof b_bar)` and `I_2 = tr cof(b_bar)`, instead of the
  difference of two `O(lambda^4)` terms. Measured against an extended-precision reference at a
  stretch `lambda`: the difference form keeps `16 - 3 log10(lambda)` digits (1.5e-7 relative at
  `lambda = 1000`), the cofactor form is exact to round-off in the principal frame and 3 to 10
  times better in a rotated frame, where the representation of `b` itself sets the limit. Results
  of the laws with an `I_2` dependence (MOORI, ISHAH, GETHH, SWANH) move at the round-off level
  (measured on a uniaxial path to a log strain of 1.5: tangent below 6e-15 relative, work below
  4e-16, stress below 2e-11 through the Newton of the stress-free components); every other law is
  bit for bit.
- Speed of the thermomechanical faces and of the closest point, results at round-off
  (`dump_results.py compare --rtol 1e-11` passes; the mechanical cutting plane is bit for
  bit): the transposed products of the heat derivatives go through `mul6_At`
  (`small_dense.hpp`, fixed order, no BLAS: MODUL and the dedicated `_T` kernels, -6 %);
  `IsotropicHardening::R_and_dR` evaluates `R` and `dR/dp` with one power or exponential
  (`dR = m R / p` for the power law); the viscoelastic mechanism sums its weighted branch
  strain only when a branch moved and keeps its strain map (`I - dEV/dE`) from `predict()`,
  applied with `mul66` (MODUL viscoelastic thermomechanical -13 %); the entropy of an entropic
  hyperelastic block at the start of the increment comes from `ElasticityModule::iso_energy`
  (the potential alone, no stress or tangent) through a two-entry memo (the end state of the
  last call, or the same start again: no evaluation in a sequential solve; thermal face of
  the entropic block with plasticity -50 %); the generic closest-point solver keeps its
  per-iteration vectors, reduced system, active set and step across iterations (-6 % on every
  closest-point law, bit for bit).
- The plastic work of the modular engine has the thermodynamic split of the dedicated kernels:
  `Wm_ir` is the isotropic hardening work `1/2 (R_n + R_n+1) Dp`, the energy stored in the back
  stresses, the trapezoid `1/2 (X_i,n + X_i,n+1) : D a_i` (`KinematicHardening::stored_increment`),
  goes to `Wm_r` (a reverse loading recovers it), and `Wm_d` is the rest of
  `1/2 (sigma_n + sigma_n+1) : D EP`. `Wm` and the stress are unchanged; `Wm_r` / `Wm_ir` / `Wm_d`
  move for `MODUL` and the adapter-served names (EPKCP, EPCHG, EPHIL...): the isotropic hardening
  energy was dissipated and the back-stress one booked irrecoverable, at the end point.
- The thermomechanical face of `MODUL` shares the multiplier assembly of its mechanical tangent
  (`ContinuumTangent` of `compute_tangent`, kept in the instance) instead of rebuilding it at the
  committed state, as the dedicated kernels do: `P_epsilon`, `invBhat` and the flux vectors are
  those of `dSdE` (the closest-point ingredients, or the caches of the last cutting-plane
  iterate). Stress, state, works, `r`, `dSdE` and the closest-point results are bit-identical;
  `drdE` of the cutting-plane modes moves by the solver tolerance (7e-10 relative), `dSdT` at
  round-off. The plastic heat derivatives take the flow direction of the last constraint
  evaluation (the direction the update moved along, as EPICP_T) and the flow Hessian
  `dLambda_dsigma` evaluated for the tangent instead of re-evaluating both at the committed
  stress (1e-15 on the measured paths).
- The modular engine and the tangent assembly in natural form, as the mechanical kernels of
  2.3: no `tensor2` / `tensor4` round trip on the hot path (the mechanism caches are read as
  engineering-Voigt matrices, the flow Hessian without the Mandel scaling: tangent bits move at
  3e-16), the per-call `std::vector`s of `compute_tangent` and `run_T` are instance scratch,
  `sigma_eff_`, `sigma_start_`, `L_cur_`, `Lt_eff_` are fixed-size, `small_lu` runs its loops
  with compile-time bounds when `n == Nmax` (same operations, same order), the von Mises
  criterion evaluates its equivalent and its flow on one deviator (`flow_voigt`, the kernel of
  `eta_stress`, now in `tensor.hpp`) and the kinematic hardening works on the engineering
  components (back stresses, flow updates and backward-Euler refreshes entry by entry, the
  `<n, n>` of the hardening modulus as a weighted contraction: the stress moves at 1e-14 with
  back stresses). Every other output is bit-identical. `sim.umat_T` on 2000 points of a cyclic
  plastic path, 1 thread, mean over the plastic increments, before -> after the whole cycle:
  `MODUL` J2 power law 3.34 -> 1.72 us per point (EPICP_T 1.68 -> 1.39), `MODUL` Prager 3.94 ->
  2.07 (EPKCP_T 2.35 -> 2.07); `sim.umat` `MODUL` J2 1.83 -> 1.37, Prager 2.22 -> 1.63 (EPICP 1.0). `benchmark/dump_results.py batch_T` dumps
  `sim.umat_T` (legacy kernels and six MODUL compositions, both integrators) for the gate.
- The dissipation of the damage mechanism is the trapezoid `1/2 (Y_n + Y_n+1) dD` on the driving
  force (it was the end-point rule `Y_n+1 dD`): the quadrature of every other work of the engine,
  exact for the linear law. `Wm_d` of a damaged composition moves at the increment order; the
  stress does not. `D'(Y)`, infinite at `Y_0+` for the power-law and Weibull laws with `n < 1`,
  enters `drdE` as it enters the mechanical tangent: not regularised.
- The invariants of `contimech.hpp` (`dev`, `Mises_*`, `J2_*`, `J3_*`, `norm_*`, `eta_*`, `deta_stress`)
  and `batch_mises` share one scalar kernel on the engineering-Voigt 6-vector: `contract_voigt`,
  `dev_voigt` and `det_sym_voigt` (`small_dense.hpp`), with the shear weight of a contraction
  (`voigt_shear_weight(a, b)`), the Mises factor and the Mises kernel (`mises_voigt`) declared once
  per `Tensor2Type` next to `voigt_shear_in`, and the Mandel shear factors derived from one table of
  exponents (`mandel_shear_exponents`, `mandel_shear_product`). `J3` is the closed-form determinant
  of the deviator (no LAPACK dispatch). `eta_strain` and `eta_norm_strain` keep the strain
  convention of their input, as before, now stated in their contract. The pair of scaled copies the
  2.3 kernels carried, and `dot6`, are gone. `batch_mises` refuses an array without 6 rows.
- `iso_operator(a, b, Tensor4Type)` builds `a Ivol + b Idev` in closed form; `Ireal`, `Ivol`,
  `Idev`, `Ireal2`, `Idev2`, `L_iso`, `M_iso`, `H_iso` and the hyperelastic volumetric operator are
  instances of it and return `mat::fixed<6,6>`; `dev`, `eta_*` return `vec::fixed<6>`, `deta_stress`
  `mat::fixed<6,6>`; `auto_sym_dyadic_operator` takes a `mat::fixed<3,3>` and returns a
  `mat::fixed<6,6>` (a `mat` argument converts). The tensor members of `state_variables` (`Etot`,
  `sigma`, `F0`, `Lt`, `Wm`...) are fixed-size: assigning another size throws `std::logic_error`;
  `statev` stays dynamic. `small_lu::solve_columns_in_place` solves a matrix in place.
- Natural form of the perf kernels of 2.3: the hyperelastic invariant tangent sums its five
  operators in order, the Eshelby quadrature folds its two weights once (no compiler pragma left in
  a `.cpp`), the single-mechanism algorithmic tangent factorizes `M` with `small_lu` instead of a
  LAPACK inverse. Results move at the round-off level (below 2e-14 relative on every solver, batch
  and micromechanics table; the heat `Q`/`r` of the thermomechanical SMA laws, differences of
  large terms, up to 3e-6 of their own 1e-7 scale). `benchmark/dump_results.py compare` takes
  `--field-rtol` for such tables.

### Fixed

- The thermomechanical face of `MODUL` built `dS/dT` and `P_theta` on the raw elastic operator
  and fluxes (`-L alpha`, `kappa`) while its tangent went through the algorithmic `M^-1`: exact
  only where the flow Hessian annihilates them (isotropic blocks, J2 flows, a spherical thermal
  stress rate), 2e-4 off for an entropic hyperelastic block with kinematic hardening (its stress
  rate is deviatoric) and inexact for any anisotropic block. The thermal trial stress rate and
  the fluxes now go through `ContinuumTangent::L_tilde` and `kappa_tilde` (`M^-1 L` and
  `M^-1 kappa` of the algorithmic assembly, `L` and `kappa` of the continuum one, no solve on
  the thermal face): `dS/dT` is as exact as `dS/dE` for every composition (1e-8 against finite
  differences under the closest point; results of the isotropic compositions move at round-off).
- The heat derivatives of a plasticity mechanism composed with damage took their flow Hessian
  at the damaged stress: the turning term is now written on the effective stress
  (`StrainMechanism::DissipationInputs`), exact for a Prager back stress under damage.
- The thermomechanical face of `MODUL` reads the kinematic form (`select_umat_T`, `sim.umat_T`):
  under the total form a hyperelastic block returns `T` and `dT/dH` as the mechanical face does.
- The solver never passed `ncp` to its thermomechanical state (`MODUL` thermomechanical blocks
  ran Fischer-Burmeister whatever the run asked); `sim.umat_T` had no `ncp` argument.
- The complementarity function asked before a modular composition was configured was not
  checked against it: `ncp="min"` on an Armstrong-Frederick composition passed its first call.
- The plugin bridge copied the material name into a 5-byte `CMNAME` buffer (an overflow for
  every 5-letter name); it now fills the 80-character space-padded `CMNAME` Abaqus defines.
- The heat derivatives `drdE` / `drdT` of the plastic thermomechanical kernels (EPICP, EPKCP,
  EPJCK) held the flow direction fixed over the increment: on a non-proportional increment they
  were off by 1e-4 of the heat (the 1e-3 tolerance of the heat-contract test). The turning of the
  direction, `1/2 Dp (d eta/d sigma) sigma_n` (the end stress drops out by homogeneity), is in the
  derivative: EPICP and EPJCK are exact to
  1e-10, EPKCP to 1e-6 (its back-stress direction is still held fixed).
- The viscoelastic branches of `MODUL` were driven by the total strain: in a mechanical block with
  a temperature change (`T_final != T_init`) they relaxed the thermal strain too (free thermal
  expansion created viscous strain and a dissipation; 2 % of the stress and 10 % of the work on a
  30 K ramp), while `PRONK` drives them with `eps - alpha (T - T_init)`. The mechanisms now see the
  thermally corrected strain (`StrainMechanism::predict`, `compute_work`); isothermal results are
  bit-identical.
- The thermomechanical solver loop recomputes `DTime` from the accepted fraction after an inforced
  increment, as the mechanical loop does: the heat of an inforced increment was integrated over the
  time of the fraction the cut had refused.
- The rate (`logarithmic_R`) and total forms of a thermomechanical block are documented as one law
  on paths with fixed principal stretch directions and two laws otherwise, with the measured
  orders (tests on a coaxial stretch and on simple shear).

## [2.3.0] - 2026-11-09

Condensed stress states (#139, #141, #145), finite-strain and thermomechanical Abaqus bridges
(#143), LLDM0 ply damage (#144), `ncp` / `integrator` run options, least-squares identification,
and the performance campaign (#147 to #153: lock-free slices, fixed-size kernels, cached
homogenization, Armadillo local storage of 36 elements). An intermediate release: the
**In progress** section above lists the fixed-size and natural-form work scheduled for 2.4.

### Breaking changes

- `copy_parameters`, `apply_parameters`, `copy_constants` and `apply_constants`
  are removed. `KeyTemplate(src, params, consts).write(dst)` copies the
  templates and substitutes the keys in one call, about 5 times faster
  (templates read once, each working file written once).
- The C++ kernel `umat_damage_weibull` is removed: no UMAT name dispatched to it. The
  Weibull damage function `damage_weibull` (Functions/damage.hpp, `sim.damage_weibull`) stays.
- The C++ kernel `umat_prony_Nfast_plastic` (no header, no UMAT name) is removed: Prony
  viscoelasticity with J2 plasticity is a `ModularMaterial` (MODUL).
- `tangent_mode=3` / `"closest_point"` is refused with a `ValueError`: the local
  integrator is now chosen apart, with `integrator="closest_point"`, and
  `tangent_mode` only takes `"none"`, `"continuum"` or `"algorithmic"`.
- `integrator="closest_point"` is refused with a `ValueError` for a law without a
  closest-point update instead of running its cutting plane silently: it serves
  EPICP, EPCHA, EPJCK, MODUL and its adapters and the SMA kernels (mechanical),
  EPICP and EPKCP (thermomechanical). A Python law (PYEXT) receives
  `tangent_mode` 0, 1 or 2 only.
- The numerical option slots of the props are removed: EPICP `props[6]`
  (min-NCP) and `props[7]` (closed-form tangent), EPKCP `props[7]`, and
  `ModularMaterial(ncp=...)`. The complementarity function is the run option
  `ncp`, and the EPICP closed-form consistent tangent is always used.
- `condense="approximate"` / `"exact"` are renamed `"spatial_face"` /
  `"material_face"` (#145).
- The thermomechanical UMATs return the heat of the increment `R` (storage
  included), not a rate (#140).

### Added

- The Ansys USERMAT plugin (`UMANS`, `umat_plugin_ans_api`) is dispatched on the small-strain
  route, as UMABA, and tested by `TUMABA` on the same case. The example plugin is rebuilt on the
  `fea_transfer` component maps (now public: `fea_components`, `ansys_components`, `fe2vec`,
  `fe2mat`...): it read the tangent and wrote the rotation row-major (transposed), hid four Wm
  slots in the USERMAT's statev, and sent condensed states as 3D. `TUMANS` checks the data layout
  on a USERMAT with a non-symmetric tangent and a non-trivial rotation. The Fortran example did
  not compile in fixed form. `sim.umat` names the plugins in its error (`is_external_plugin`).
- `KeyTemplate.write(dst, test=i)`: a constant holds one value per test
  (`input_values`, e.g. the fibre angle of each specimen) and the value of test
  `i` is substituted. A constant with a single value warns: it belongs in the
  template, not in a key.
- `identification(..., method="least_squares")`: bounded trust-region
  reflective least squares, parameters scaled to [0, 1] (logarithmically for
  positive bounds), `n_starts` starting points, `n_threads` for the Jacobian
  columns or the generations of differential evolution. `calc_residuals`
  returns the residuals whose sum of squares is `calc_cost`. Differential
  evolution remains the default.
- Run options `ncp="fischer_burmeister" | "min"` and
  `integrator="cutting_plane" | "closest_point"` in `solve`, `sim.umat` and
  `sim.umat_T`. `min` applies to EPICP, EPKCP and MODUL (also next to Prony and
  damage mechanisms), not to Armstrong-Frederick back stresses.
- `simcoon.rotate_voigt`: batch rotation of Voigt stresses, strains and
  stiffness or concentration tensors by one rotation matrix per point, without
  the GIL.
- Native dS/dE of the finite-strain laws built on F, on demand.
- C++: `cubic_coefficients` and `is_isotropic(L, Tensor4Type)` (constitutive.hpp; the isotropy
  relation follows the Voigt convention of the type), `spectral_congruence` (eig_sym3.hpp),
  `add_linearop_eigsym` (contimech.hpp), replacing private copies.
- `isochoric_invariants` takes a batch, (3,3,N) tensors or (6,N) Voigt columns, as
  `isochoric_pstretch` does; both share one implementation (parallel, without the GIL).
- Condensed stress states (`nshr`, plane stress, shells, beams, trusses) in
  `sim.umat`, the solver and the Abaqus bridges, with `condensation_serves`
  (#139, #141, #145).
- Finite strain (NLGEOM) and thermomechanical finite strain in the Abaqus
  bridges and the solver, `tangent_output` for `umat_T` (#143).
- LLDM0 ply damage model (Ladevèze–Le Dantec) (#144).
- STATEV size checks and typed exceptions in the Abaqus UMATs: numerical
  failures request a step cut, input errors abort (#146).
- `slice_view`: lock-free aliases of cube slices in parallel loops (#147).
- GOH 2006 tube-inflation example for HOLZA (#142).
- `benchmark/`: batch benchmarks and bit-for-bit dumps of the solver outputs.

### Changed

- Armadillo keeps matrices of up to 36 elements in local storage (`ARMA_MAT_PREALLOC`, default 16;
  CMake cache `SIMCOON_ARMA_MAT_PREALLOC`): the 6x6 operators of the kernels no longer allocate.
  The definition changes the layout of `arma::Mat` and is exported with the `simcoon` CMake target,
  so everything linked to simcoon (bindings, UMEXT/UMABA/UMANS plugins) must be compiled with it:
  link the target through CMake, or pass `-DARMA_MAT_PREALLOC=36` by hand. Results bitwise
  unchanged.
- `kelvin_series_step` and `maxwell_parallel_step` take a `state_derivatives` flag (default
  `true`): ZENER, ZENNK and PRONK skip the thermomechanical derivatives they do not read. Results
  bitwise unchanged; the two exported symbols change.
- `pstretch`, `isochoric_pstretch` and `isochoric_pstretch_from_V/b` use the fixed-size
  `eig_sym_3x3` instead of LAPACK: OGDEN and the lazy isochoric stretches differ from the LAPACK
  result at the 1e-12 relative level.
- The fixed-size kernels that the perf code had copied file by file live once in
  `Simulation/Maths`: `small_dense.hpp` (3x3 products `mul3`, `mul3_AtB`, `mul3_ABt`, the 6-vector
  `dot6` and rank-one `outer6`, next to `mul6`/`mul66`), the new `small_voigt.hpp` (the Voigt index
  tables, `mat_from_voigt` / `voigt_from_mat` on the stack), `lanes.hpp` (two-lane arithmetic) and
  `rotation.hpp` (`is_identity_rotation`). `tensor.hpp` adds the typed forms `voigt_to_mat` /
  `mat_to_voigt` on `Tensor2Type`, used by `tensor2` itself and by the MODUL hardening. The local
  copies in `objective_rates.cpp`, `hyperelastic.cpp`, `contimech.cpp`, `eshelby.cpp`,
  `fastor_bridge.hpp`, `hardening.cpp` and `modular_umat.cpp` are gone; results bitwise unchanged.
- EPKCP thermomechanical: the cutting plane evaluates the power-law hardening through
  `PowerLawHardening` (C1 blend below p = 1e-6), as EPICP and its own closest point; for
  m < 1 the first plastic increment no longer meets an infinite slope.
- Faster kernels, results bitwise unchanged unless stated: reuse of the
  ModularUMAT instances, fixed-size 3x3 spectral solves and small dense LU,
  Eshelby integration and cached homogenization, closed-form
  Fischer-Burmeister for one and two mechanisms.
- The Chaboche, composite and MOORI identification examples use the least
  squares; the JSON-keys and analytical hyperelastic examples keep
  differential evolution.

### Fixed

- The copies of the phase state variables: the copy constructor of `state_variables` skipped
  `tangent_mode` and `ncp` (a phase copy fell back to the default tangent and to
  Fischer-Burmeister), `state_variables_M/T::operator=` and `copy_fields_M/T` re-listed the
  common fields instead of calling the base operations, and `construct()` fell through from
  `sv_type = 0` into the mechanical case: `sv_type` is now 1 (mechanical) or 2 (thermomechanical),
  any other value throws. The dead `isv.hpp` is removed. Test `Tstate_variables` (#149).
- A legacy kernel given too few state variables (`EPICP` with `nstatev = 1`, alone or as the
  sub-phase of a mean-field scheme) failed with Armadillo's bare `Mat::operator(): index out of
  bounds`: the UMAT dispatch now raises `std::invalid_argument` (`ValueError`) naming the law and
  its `nstatev`, as the modular adapter already did upfront.
- An invalid elastic convention ended the process with `exit(0)` (`M_iso`, `L_cubic`, `M_cubic`,
  `L_ortho`, `M_ortho`, `L_isotrans`, `M_isotrans`; from Python the interpreter quit with a success
  code) or, in `L_iso`, returned a zero stiffness: they now throw `std::invalid_argument`
  (`ValueError` in Python).
- Small code defects without effect on results: `assert(Y_crit(n))` out of bounds in
  `Fischer_Burmeister(_limits)` (a Debug build aborted), `variant::build` did not store `g`,
  the `state_variables_T` default constructor left `Wm`/`Wm_start` to the Armadillo default,
  an unreachable `HfR = 0.5*a2* -a3` branch of the thermomechanical unified_T closest point.
- Copies of `step_meca` / `step_thermomeca` lost their loading: the copy constructor set
  `BC_mecas` from `mecas`, the assignment skipped `BC_mecas`, `BC_Ts`, `control_type` and
  `tab_data`. The copy operations of `step`, `step_meca` and `step_thermomeca` are now the
  memberwise defaults (test `Tstep`). Nothing in simcoon copied a step.
- Under finite strain the solver ran UMEXT as a no-op (unchanged, zero stress) and failed on
  UMABA with "Unknown umat name": the plugins are now refused with an explicit error.
- `Eshelby_penny` set the in-plane shear S_2323 (Voigt 23) to 1 and S_1212 to 0: now
  S_1212 = S_1313 = 1/2 (1 in engineering Voigt) and S_2323 = 0, the flat oblate limit.
  No homogenization scheme called it.
- `d2lagrange_pow_1` placed `p0` wrongly (exact only for p0 = 1); its test now checks it
  against a finite difference of `dlagrange_pow_1`. No law called it.
- Documentation: .cpp comments cut to short implementation notes, contracts (props,
  statev, theory) moved to the header Doxygen, dead code and wrong `@file` banners removed;
  the EPCHA header example read the back-strains as the backstresses (statev 20-31).
- `isochoric_pstretch` ignored `J` on a single point (it recomputed it from the
  tensor), unlike its batch form.
- Race on the Eshelby quadrature tables between concurrent solves.
- MIHEN crash (null pointer) and MISCN failure on the second block of a
  loading path.
- `n_threads` only took effect for 1 thread: it is now honoured under GCD and
  OpenMP, and `Lt_convert` takes it too.

## [2.2.0] - 2026-10-14

Tensor bases (#126, #127, #128), cached rotation operators (#130), Eshelby memo
and lazy fields (#129), closest-point return mapping (#131, #133), Johnson-Cook
(#85), analytic SMA tangents (#136), logarithmic U (#137). See the
[release notes](https://github.com/3MAH/simcoon/releases/tag/2.2.0).

## [2.1.0] - 2026-10-01

See the [release notes](https://github.com/3MAH/simcoon/releases/tag/2.1.0).

## [2.0.1] - 2026-09-09

See the [release notes](https://github.com/3MAH/simcoon/releases/tag/2.0.1).

## [2.0.0] - 2026-09-07

See the [release notes](https://github.com/3MAH/simcoon/releases/tag/2.0.0).

[Unreleased]: https://github.com/3MAH/simcoon/compare/2.7.1...HEAD
[2.7.1]: https://github.com/3MAH/simcoon/compare/2.7.0...2.7.1
[2.7.0]: https://github.com/3MAH/simcoon/compare/2.6.0...2.7.0
[2.6.0]: https://github.com/3MAH/simcoon/compare/2.5.1...2.6.0
[2.5.1]: https://github.com/3MAH/simcoon/compare/2.5.0...2.5.1
[2.5.0]: https://github.com/3MAH/simcoon/compare/2.4.0...2.5.0
[2.4.0]: https://github.com/3MAH/simcoon/compare/2.3.0...2.4.0
[2.3.0]: https://github.com/3MAH/simcoon/compare/2.2.0...2.3.0
[2.2.0]: https://github.com/3MAH/simcoon/compare/2.1.0...2.2.0
[2.1.0]: https://github.com/3MAH/simcoon/compare/2.0.1...2.1.0
[2.0.1]: https://github.com/3MAH/simcoon/compare/2.0.0...2.0.1
[2.0.0]: https://github.com/3MAH/simcoon/compare/2.0.0b1...2.0.0
