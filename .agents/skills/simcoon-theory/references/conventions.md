# simcoon conventions for derivations

Confirm in the cited header before relying on any line.

## Vectors and tensors
- Voigt order `[11, 22, 33, 12, 13, 23]`. Units: MPa, consistent strain (no percent).
- Strain-type 6-vectors carry **engineering** shear (factor 2); stress-type do not. The typed
  API (`tensor.hpp`: `tensor2`, `tensor4`; Python `Tensor2`, `Tensor4`) carries the type, so
  a stiffness contracted with a strain yields a stress with no manual factor.
- `tensor4` stores Kelvin-Mandel internally; external matrices are engineering Voigt 6x6.
- Strain-concentration tensors use the engineering-Voigt convention; identity is `eye(6)`.
- Elastic constructors: `L_iso([E,nu],"Enu")`, `M_iso`, `L_cubic`, `L_isotrans`, `L_ortho`;
  convention strings such as `"Enu"`, `"EnuG"`, `"Cii"`. MODUL props start with
  `elasticity_type`, then the block (convention code, constants, expansion coefficients);
  full layout in the Doxygen of `ModularUMAT::configure_from_props`.
- Rotations: `simcoon::Rotation` (quaternion). Euler convention pinned to zxz extrinsic,
  applied actively from material to global frame (`EULER_SEQ` in `rotation.py`);
  degrees appear only in JSON/dict inputs. Stored strain-like and stress-like state rotate
  with different kernels: declare the type of each internal variable.

## Work and energy
- `Wm` total mechanical work, `Wm_r` recoverable/stored, `Wm_ir` irrecoverable stored,
  `Wm_d` dissipated. All cumulative path integrals, reset on `start`.
- SMA models: `Wm_ir = 0` always.
- Thermomechanical kernels return the heat rate `r`; the solver reports the heat exchanged by
  the RVE as `Q = -r` (`docs/simulation/output.rst`).
- In MODUL each mechanism reports its own split through `compute_work`; the orchestrator
  closes the balance so that `Wm = Wm_r + Wm_ir + Wm_d` holds exactly.

## Finite strain
- **Kirchhoff route (2.1).** EVERY native kernel carries the Kirchhoff stress `tau` in its
  `sigma` argument, hyperelastic ones included; Cauchy `tau / J` is formed only at output
  (solver `Stress` field, `sim.umat`). The per-kernel declaration is the registry row
  (`umat_entry::convention`, `umat_registry.cpp`; read by `output_convention_of`); only UMEXT/UMABA are `cauchy`.
  `Wm` is accumulated on `tau` per REFERENCE volume.
- Box tangent = derivative of the transported Kirchhoff stress with respect to the kernel's
  strain increment, **no** `J`, expressed IN the solver's corate (the corate is passed to the
  finite kernels; `Dtau_LieDD_2_DtauDe_corate` / `DSDE_2_DtauDe_corate`).
- Corate ids: 0 Jaumann, 1 Green-Naghdi, 2 logarithmic (Xiao-Bruhns-Meyers), 3 log_R,
  4 Truesdell, 5 log_F. **User policy: 3 is the production default; 0, 1 and 5 are for
  research/comparison.** Judge each corate against its OWN intended theory, never against
  Jaumann (the user considers it a crude approximation, not a reference).
  - Log family, all accumulating `ln V`: 2 (closed form `ln V1 - DR ln V0 DR^T`, exact),
    3 (`A^R : D`, polar `DR`), 5 (`A^F : D`, "A^R with R -> F", similarity transport
    `DF X DF^-1`; within 1e-4 of corate 3 in simple shear).
  - 4 Truesdell is a GENUINE convected (Oldroyd) rate since 2.1: `DF = F1 F0^-1` exactly,
    Kirchhoff stress upper-convected `DF tau DF^T`, strain lower-convected `DF^-T e DF^-1`
    with the closed-form Almansi increment `1/2 (I - (DF DF^T)^-1)`, so the accumulated
    strain is exactly `e_A = 1/2 (I - b^-1)`; box = Lie tangent (FD-verified).
- **Transport rule (2.1, "B1").** In an increment the kernel receives `etot` and its start
  stress transported with THE CURRENT increment's `DR` (done in `select_umat_M_finite`;
  `set_start` stores them untransported), and it rotates its own tensorial internal variables
  with the same `DR`. Before 2.1 the three lived in different frames (spurious plasticity under
  rigid rotation, ~60 % error in Biot control under spin). Control type 3 prescribes its
  Kirchhoff increments, and rebuilds `F = exp(e) R`, in the POLAR frame (`BC_R DR BC_R^T`),
  whatever the corate. Guards: `test_finite_objectivity.py`.
- Conversions between the box tangent and material/spatial tangents are exact spectral
  (Daleckii-Krein): `DtauDe_2_DSDE`, `DSDE_2_DtauDe`, `DtauDe_corate_2_DSDE`.
- Control types (`solver/maps.py`): 1 small strain with Kirchhoff stress, 2 Green-Lagrange
  strain with second Piola-Kirchhoff stress, 3 logarithmic strain with Kirchhoff stress,
  4 right stretch U (identity is 1, not U - I) with Biot stress, 5 full deformation gradient,
  6 displacement gradient.
- Path generation between two deformation gradients uses the logarithm of **F** (constant
  velocity gradient, exact endpoint), not of V: the polar route invents mid-path stretch.
- Hyperelastic block inside MODUL: elastic left Cauchy-Green from the elastic log strain,
  `b_el = exp(2 eps_el)`, `J_el = exp(tr eps_el)`; it defines `psi(eps_el) = W(b_el) + U(J_el)`
  per REFERENCE volume like every other law (`J_el` is only the argument of U). For isotropic W,
  `tau = dpsi/deps_el` (Hill). For anisotropic W (HOLZA) the returned `tau` is not the gradient:
  in the eigenbasis of `V_el`, `tau_ij = t_ij / sinh(t_ij) * T0_ij`, `t_ij = ln(l_i/l_j)` (theory
  review derivation, not measured). Corate 3 is passed because the potential is evaluated at
  `F := V_el`, whose polar rotation is I.
- Results keys: `Strain` is the strain accumulated by the corate (`ln V` for 2/3/5, Almansi for
  4; `LogStrain` is an alias), `GreenLagrange` is E (`solver/results.py`).
- **Material frame (2.1, fix/2.1-anisotropy).** Box kernels (`material_frame` in the
  registry row, `umat_registry.cpp`) run in a frame that follows the material: `R_hat = DR * sv.R` for
  corates 0-3 (frame-relative increment exactly I, kernel called with DR = I), polar R(F1) for
  4/5 (dispatcher transports declared statev tensors with the rotation-free M, by variance;
  undeclared kernels refused under 4/5). Statev tensors are material-frame components. Measured:
  ELORT/HYPOO/any corate objective under rigid rotation to 1e-13; HYPOO == ELORT even for
  orthotropic L in shear for corates 0-3 (the old 74 % gap was entirely lab-fixed axes); under
  corate 5 a genuine ~6 % gap remains (similarity with a stretch does not commute with
  anisotropic L); MODUL-HOLZA now converges (1st order) to standalone HOLZA (was x4e4 off).
  `A^R : D` IS conjugate to `(A^R)^-1 : tau` (Hill T0); for anisotropic L the common law
  `tau = L_R : ln V` is Cauchy-elastic, not hyperelastic (factor t/sinh t off-diagonal).
- Corate 5 box = `C^J : (A^F)^-1` (chain rule), FD-verified, equals the log box for isotropic laws
  (the old Lie box was 8-13 % off).
- Thermomechanical route: small strain only (enforced), `tau = sigma = PKII`. Fixed in 2.1: Prony
  branch driving force includes the thermal strain (free expansion was 13 % off), the viscous
  heat source uses actual increments `r = (Dgamma - (T+DT) alpha:dsigma - rho c_p DT)/DTime`
  (was 0 / wrong sign during a hold), `Wt_ir +=`.

## Tangent operators
- `parameter.hpp`: `tangent_none` 0, `tangent_continuum` 1, `tangent_algorithmic` 2
  (default), `tangent_closest_point` 3 (reserved).
- `tangent_assembly.hpp`: `assemble_continuum_tangent`, `assemble_algorithmic_tangent`
  (lead-mechanism framework; the algorithmic one needs the flow Hessians, supplied lazily
  through a `HessianProvider`, in MODUL by `dLambda_dsigma`).
- FEA bridges (`fea_transfer.hpp`): with NLGEOM in 3D, Abaqus `DDSDDE` = `abaqus_jacobian(Lt, sigma)`,
  the kernel tangent plus the symmetrized `sigma (x) I` Jaumann term; Ansys takes the kernel
  tangent as is. fedoo consumes the box tangent through
  `Lt_convert`.

## Numerical constants
`iota = 1e-12` (zero-time test), `limit = 1e-9`, `precision_umat = 1e-9`,
`maxiter_umat = 100`, `precision_micro = 1e-6`.
