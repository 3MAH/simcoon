# Topic notes beyond single-law derivations

## Objective rates and kinematics
- Organizing principle used in the manuscript: a rate is a transport of the stiffness along
  the motion; Oldroyd-type transport coincides with log_F, additivity of `ln V` singles out
  the logarithmic rate. For Saint-Venant-Kirchhoff the routes collapse.
- A new rate needs: spin or transport operator, the matching strain-increment corrector,
  the tangent conversion, energy consistency over a closed cycle, and the simple-shear
  signature. Check eigenvalue coalescence explicitly (spectral formulas are singular there).
- The frame increment of corates 4 and 5 is `DF`, non-orthogonal. Corate 5 (log_F) transports
  by similarity `DF X DF^-1`; corate 4 (Truesdell) keeps each tensor's variance: stress-like
  `DF X DF^T`, strain-like `DF^-T X DF^-1`. A symmetrized similarity keeps only the rigid spin to
  first order: it is NOT a convected transport (that was corate 4's defect before 2.1).

## Hyperelasticity in isochoric invariants (`Functions/hyperelastic.hpp`)
- Family served by `generic_hyper_invariants` and by the MODUL elasticity block:
  `W(I1_bar, I2_bar) + U(J)`, plus fibre pseudo-invariants for anisotropic potentials.
  The kernel needs only the first and second derivatives of W with respect to each
  invariant (`hyper_invariants_dW`); stress and box tangent come from
  `hyper_invariants_response`. A new potential is a derivative table, not a new kernel.
- Anisotropy (HOLZA, Gasser-Ogden-Holzapfel): the pushed-forward generalised structure
  tensor `A_i = kappa_d b_bar + (1 - 3 kappa_d) a_bar_i (x) a_bar_i`, whose trace is the
  pseudo-invariant `I4*_i = kappa_d I1_bar + (1 - 3 kappa_d) I4_i`. Because `b_bar` and
  `a_bar (x) a_bar` share the same convected rate form, `dI4*/dt = 2 dev(A_i) : d`, exactly
  the relation `I1_bar` satisfies with `b_bar`: this is what lets the anisotropic tangent
  reuse the isotropic machinery. Derive any new anisotropic invariant in that form.
- Tension-only switch acts on the *generalised* invariant `I4* < 1`, not on fibre
  compression: with `kappa_d > 0` a shortened fibre can still be active.
- Assumption to state: additive separability in the invariants (no cross second
  derivatives). Coupled potentials are outside the current framework.
- Known approximations to state in any composition: in MODUL the fibres are pushed forward
  with the elastic stretch `V_el`, so plastic or viscous strain does not reorient them (no
  plastic deformation gradient exists in the additive corotational kinematics); Prony
  branches are isotropic; one scalar damage variable degrades matrix and fibres alike.
  Damage alone composes exactly. The push-forward uses `V_el`, whose polar rotation is I; the
  fibres are expressed in the lab frame (anisotropy axes are not convected, B2).
- Verification template (`test_hyper_holzapfel.py`): fibre stiffness to zero recovers the
  isotropic potential; full dispersion `kappa_d = 1/3` is isotropic; no stiffness in fibre
  compression; stress = finite difference of the energy; tangent = finite difference of the
  stress; rotating fibres and motion together rotates the stress.

## Micromechanics
- Eshelby tensors and interaction tensors in `Homogenization/eshelby.hpp`; schemes
  (Mori-Tanaka, self-consistent, periodic layers) in `Micromechanics/schemes.hpp`.
- State for each scheme: reference medium, concentration relation, which tangent of the
  phases enters (`multiphase.cpp` pins sub-phases to `tangent_continuum`), convergence criterion.
- Check limits: dilute, equal phases (must return the phase law), Voigt and Reuss bounds.

## SMA
- Transformation, reorientation and twinning are separate mechanisms with separate moduli.
  The reorientation modulus is a classical kinematic-hardening modulus in MPa, not scaled by stress.
- The transformation functions are singular at phase fraction 0 and 1: `lagrange_pow_0/1` on the
  fraction is the reference regularization (`unified_T.cpp`, `unified_TR.cpp`, `SMA_mono.cpp`).
  Same idiom for the power-law hardening onset in `Modular/hardening.hpp` (cutoff `p_reg = 1e-6`).
- A reference temperature inside the transformation zone makes the initial state singular.

## Viscoelasticity
- Prony convention: the elasticity block is the instantaneous stiffness; the relaxed one is
  the instantaneous minus the sum of branch moduli. A stationary-condition answer at
  `DTime = 0` silently relaxes a branch at every block boundary: rate terms inactive there.

## ML constitutive surrogates (`simcoon.ml`, branch `feature/ml` only)
- Recurrent cells (LSTM, LMSC of Bonatti and Mohr 2022, arc-length state-space cell).
  Requirements to state: causality, state carried explicitly, self-consistency at zero
  increment, closed-form tangent, objectivity handled by the box not by the network.
- Losses come from `simcoon.identify.calc_cost`; report MAPE, weighted MAPE and R2.
