/* This file is part of simcoon.

simcoon is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

simcoon is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with simcoon.  If not, see <http://www.gnu.org/licenses/>.

*/

/**
 * @file modular_umat.hpp
 * @brief Modular UMAT orchestrator for composing constitutive models.
 *
 * This class orchestrates the composition of:
 * - Elasticity module (isotropic, cubic, transverse isotropic, orthotropic)
 * - Multiple strain mechanisms (plasticity, viscoelasticity, damage)
 *
 * It provides a unified return mapping algorithm that handles all
 * coupled constraints from the different mechanisms.
 *
 * Usage example (isotropic elasticity + von Mises plasticity with Voce hardening):
 * @code
 *   ModularUMAT mumat;
 *   int offset = 0;
 *   arma::vec props = {210000, 0.3, 1.2e-5, 300, 100, 10};
 *   mumat.set_elasticity(ElasticityType::ISOTROPIC, props, offset);
 *   mumat.add_plasticity(YieldType::VON_MISES, IsoHardType::VOCE,
 *                        KinHardType::NONE, 1, 1, props, offset);
 *   mumat.initialize(nstatev, statev);
 *   mumat.run(...);
 * @endcode
 *
 * @see ElasticityModule, StrainMechanism, PlasticityMechanism,
 *      ViscoelasticMechanism, DamageMechanism
 * @version 1.0
 */

#pragma once

#include <memory>
#include <vector>
#include <string>
#include <armadillo>
#include <simcoon/parameter.hpp>
#include <simcoon/Continuum_mechanics/Umat/Modular/elasticity_module.hpp>
#include <simcoon/Continuum_mechanics/Umat/Modular/strain_mechanism.hpp>
#include <simcoon/Continuum_mechanics/Umat/return_mapping.hpp>

namespace simcoon {

// Forward declarations
class PlasticityMechanism;
class ViscoelasticMechanism;
class DamageMechanism;
enum class YieldType;
enum class IsoHardType;
enum class KinHardType;
enum class DamageType;

/**
 * @brief Modular UMAT orchestrator
 *
 * This class provides a composable constitutive model framework where
 * different elasticity types and strain mechanisms can be combined.
 *
 * State ownership: each StrainMechanism owns its internal variables. The
 * orchestrator serializes the composed state as
 *   statev = [T_init | mechanism 0 | mechanism 1 | ...]
 * in composition order, by assigning each mechanism a base offset at
 * initialize() and delegating pack/unpack/rotate/set_start per mechanism.
 */
class ModularUMAT {
private:
    // Modules
    ElasticityModule elasticity_;
    std::vector<std::unique_ptr<StrainMechanism>> mechanisms_;
    arma::vec::fixed<6> sigma_eff_;   ///< Effective (undamaged) stress of the last refresh_stress; what every mechanism works on

    // Constraint-row offset per mechanism; computed once in initialize() and
    // reused by every FB iteration (it only changes if mechanisms are
    // added/removed, which is disallowed after initialize()).
    std::vector<int> mech_offset_;

    // State
    double T_init_;         ///< Initial temperature
    arma::vec::fixed<6> sigma_start_; ///< Stress at start of increment
    /// Elastic block's tangent at the elastic strain of the LAST
    /// refresh_stress() call (return_mapping() starts with one). Carries no
    /// damage factor, so it is not d(sigma)/d(eps) of the model. The multiplier
    /// Jacobian and the consistent tangent must see the tangent of the state
    /// the stress was evaluated at, or Newton loses its quadratic rate.
    arma::mat::fixed<6, 6> L_cur_;
    arma::mat::fixed<6, 6> Lt_eff_;   ///< Tangent of the effective stress (before the damage stress_map), compute_tangent
    /// Memo of start_iso_energy(), keyed on (Etot, DR, T, statev): slot 0 the last start state it
    /// evaluated, slot 1 the end state of the last run_T (the next start of a sequential path)
    std::vector<double> iso_key_[2], iso_key_scratch_;
    double iso_W_[2] = {0., 0.};   ///< \f$ \bar{W} \f$ of the two memo slots
    bool stress_mapped_ = false;   ///< Whether compute_tangent applied a stress_map (Lt_eff_ then differs from Lt)
    /// The multiplier assembly of the last compute_tangent (algorithmic or closest-point operator):
    /// sensitivities, its rows (mechanism, constraint) and the flux / gradient vectors it was built
    /// from, read by run_T so the thermal face shares one assembly with dSdE as the dedicated kernels
    ContinuumTangent ct_;
    std::vector<std::pair<size_t, int>> ct_rows_;
    arma::mat ct_kappa_, ct_dPhi_;   ///< 6 x N, one column per row of ct_
    bool ct_cached_ = false;
    /// Per-call scratch of compute_tangent and run_T (one instance per thread): the capacity is kept
    std::vector<std::pair<size_t, const arma::mat*>> algo_;
    std::vector<int> rows_;
    arma::mat dLambda_l_;   ///< 6 x 6N, the Hessians of the rows side by side
    std::vector<std::pair<size_t, int>> rows_T_;   ///< the multiplier rows run_T reads
    arma::vec Phi_m_, Y_crit_m_;   ///< one mechanism's constraints and their scales (evaluate_constraints, run_T)
    bool initialized_;      ///< Whether initialize() has been called

    /// The multiplier sub-system of the committed state for the rows @p rows (global constraint
    /// indices): \f$ \hat{B} = -B \f$ restricted to them, @p sigma the stress assemble_jacobian() reads
    void multiplier_jacobian(const arma::vec& sigma, const std::vector<int>& rows, arma::mat& Bhat);

    // Return-mapping controls (local internal-equilibrium Newton loop)
    int maxiter_;           ///< Maximum iterations for return mapping
    double precision_;      ///< Convergence tolerance
    NCPMethod ncp_ = NCPMethod::fischer_burmeister;   ///< complementarity function of the local Newton (set_ncp)
    bool nonlinear_kinematic_ = false;   ///< an Armstrong-Frederick back stress is configured (set_ncp refuses min-NCP)

    /// Composition invariant cached by initialize(): the flow-rule drift
    /// guard of run() is armed only when at least TWO guarded constraint
    /// ROWS are present (across one or several mechanisms) — the
    /// multi-surface configuration where the FB tug-of-war pathology lives.
    /// A single guarded row keeps the unguarded legacy-CCP commit semantics
    /// and commits identically to its reference kernel.
    bool drift_guard_armed_{false};

    // Closest-point integrator (tangent_mode == tangent_closest_point): the converged solve
    // of the last return_mapping (converged == false when that branch did not run), read by
    // compute_tangent for the exact operator.
    ReturnMappingResult cpp_result_;

public:
    /**
     * @brief Default constructor
     */
    ModularUMAT();

    // Disable copy, allow move
    ModularUMAT(const ModularUMAT&) = delete;
    ModularUMAT& operator=(const ModularUMAT&) = delete;
    ModularUMAT(ModularUMAT&&) = default;
    ModularUMAT& operator=(ModularUMAT&&) = default;
    ~ModularUMAT() = default;

    // ========== Configuration ==========

    /**
     * @brief Set elasticity module
     * @param type Elasticity type
     * @param props Material properties
     * @param offset Current offset in props (will be updated)
     */
    void set_elasticity(ElasticityType type, const arma::vec& props, int& offset);

    /// Kinematic form of the finite-strain update, forwarded to the elasticity block
    /// (ElasticityModule::set_kinematic_form). Default: rate.
    void set_kinematic_form(KinematicForm kinematic_form) noexcept { elasticity_.set_kinematic_form(kinematic_form); }

    /**
     * @brief Add a plasticity mechanism
     * @param yield_type Type of yield criterion
     * @param iso_type Type of isotropic hardening
     * @param kin_type Type of kinematic hardening
     * @param N_iso Number of isotropic hardening terms
     * @param N_kin Number of kinematic hardening terms
     * @param props Material properties
     * @param offset Current offset in props (will be updated)
     * @return Reference to the added mechanism
     */
    PlasticityMechanism& add_plasticity(
        YieldType yield_type,
        IsoHardType iso_type,
        KinHardType kin_type,
        int N_iso,
        int N_kin,
        const arma::vec& props,
        int& offset
    );

    /**
     * @brief Add a viscoelastic mechanism (Prony series)
     * @param N_prony Number of Prony terms
     * @param props Material properties: per Prony branch a quadruple
     *        (E_i, nu_i, etaB_i, etaS_i) — same layout as the legacy PRONK/ZENNK
     * @param offset Current offset in props (will be updated)
     * @return Reference to the added mechanism
     */
    ViscoelasticMechanism& add_viscoelasticity(
        int N_prony,
        const arma::vec& props,
        int& offset
    );

    /**
     * @brief Add a damage mechanism
     * @param damage_type Type of damage evolution law
     * @param props Material properties
     * @param offset Current offset in props (will be updated)
     * @return Reference to the added mechanism
     */
    DamageMechanism& add_damage(
        DamageType damage_type,
        const arma::vec& props,
        int& offset
    );

    /**
     * @brief Configure from props array
     *
     * Props format:
     * - props[0]: elasticity_type (0=iso, 1=cubic, 2=trans_iso, 3=ortho,
     *   4=hyper_invariants)
     * - props[1..N_el]: elasticity block. Linear types: convention code
     *   (IsoConv/CubicConv/..., selects the interpretation of the constant
     *   slots) then the constants; HYPER_INVARIANTS: potential, n_params,
     *   parameters, alpha, omega — see ElasticityModule::configure
     * - props[N_el+1]: num_mechanisms
     * - For each mechanism:
     *   - props[i]: mechanism_type (0=plasticity, 1=viscoelasticity, 2=damage)
     *   - For plasticity (type 0):
     *     - yield_type, iso_type, kin_type, N_iso, N_kin, sigma_Y, [yield params], [iso params], [kin params]
     *   - For viscoelasticity (type 1):
     *     - N_prony, then N_prony quadruples of (E_i, nu_i, etaB_i, etaS_i)
     *   - For damage (type 2):
     *     - damage_type (0=linear, 1=exp, 2=power, 3=weibull), Y_0, Y_c, [type-specific params]
     *
     * @param props Material properties vector
     * @param offset Starting offset (default: 0)
     */
    void configure_from_props(const arma::vec& props, int offset = 0);

    /**
     * @brief Initialize internal variables
     * @param nstatev Number of state variables
     * @param statev State variable vector
     */
    void initialize(int nstatev, arma::vec& statev);

    // ========== Accessors ==========

    /**
     * @brief Get the elasticity module
     * @return Const reference to elasticity module
     */
    [[nodiscard]] const ElasticityModule& elasticity() const noexcept { return elasticity_; }

    /**
     * @brief Get number of mechanisms
     * @return Number of strain mechanisms
     */
    [[nodiscard]] size_t num_mechanisms() const noexcept { return mechanisms_.size(); }

    /**
     * @brief Get mechanism by index (its internal variables are reachable
     * through StrainMechanism::variables())
     * @param i Index
     * @return Reference to mechanism
     */
    StrainMechanism& mechanism(size_t i) { return *mechanisms_[i]; }
    const StrainMechanism& mechanism(size_t i) const { return *mechanisms_[i]; }

    /// Controls of the local return-mapping Newton loop — the internal
    /// (material-point) equilibrium iteration, not the global solver.
    /// Defaults: 100 iterations, 1e-9.
    void set_return_mapping_params(int maxiter, double precision) {
        maxiter_ = maxiter;
        precision_ = precision;
    }

    /**
     * @brief Complementarity function of the local Newton (the @c ncp option of the run), read by
     *        the cutting plane and by the closest point.
     *
     * Under the cutting plane min-NCP is refused with an Armstrong-Frederick back stress (run()
     * throws): the cutting plane integrates it along its own iterates, so the full min-NCP steps
     * give a different, and on coarse increments much less accurate, return than the damped
     * Fischer-Burmeister ones (up to 0.46 off the closest-point update where Fischer-Burmeister
     * stays at 0.04, on the Chaboche identification programmes), and the residual does not grow,
     * so the fallback cannot catch it. The closest point solves one backward-Euler system whose
     * root does not depend on the step function, so it takes min-NCP for every composition
     * (measured against Fischer-Burmeister: the same return to the local tolerance).
     */
    void set_ncp(NCPMethod ncp);

    /**
     * @brief Get total number of state variables required
     * @return nstatev
     */
    int required_nstatev() const;

    /**
     * @brief Check if initialized
     * @return True if initialize() has been called
     */
    [[nodiscard]] bool is_initialized() const noexcept { return initialized_; }

    // ========== Main UMAT Entry Point ==========

    /**
     * @brief Run the constitutive model update
     *
     * This is the main entry point that performs:
     * 1. Unpack state variables
     * 2. Apply rotation for objectivity
     * 3. Elastic prediction
     * 4. Return mapping (if inelastic)
     * 5. Compute consistent tangent
     * 6. Compute work quantities
     * 7. Pack state variables
     *
     * Rejection policy: an unusable committed state asks for a step cut
     * (\f$ \Delta t_{new}/\Delta t = 0.5 \f$) instead of being packed. Rejected
     * are a non-finite stress, a non-converged closest-point solve, a runaway
     * COMMITTED multiplier (multiplier_cap, checked on the state, not on the raw
     * FB row, which can be smaller after clipped excursions), and a state that
     * drifted from the flow rule (state_drift: a spurious converged root of an
     * oscillating FB Newton, invisible to every residual check; armed per
     * drift_guard_armed_). Thresholds are per mechanism, infinity opts out.
     * Negative multipliers need no check: PlasticityMechanism projects onto
     * \f$ p \ge p_{start} \f$ and PowerLawHardening is regularized at onset. The
     * closest-point branch satisfies the flow rule by construction (no drift guard).
     * On rejection statev is left untouched, sigma is reset to its start value and
     * Lt to the elastic tangent of the start state, so the output stays a
     * self-consistent triple: the solver's inforce-at-Dn_mini branch commits it
     * without re-running the UMAT.
     *
     * @param umat_name UMAT identifier
     * @param Etot Total strain at end of increment
     * @param DEtot Strain increment
     * @param sigma Output: stress at end of increment
     * @param Lt Output: consistent tangent modulus
     * @param L Output: ground-state elastic stiffness (ElasticityModule::L0)
     * @param DR Rotation increment matrix
     * @param nprops Number of properties
     * @param props Material properties
     * @param nstatev Number of state variables
     * @param statev State variables
     * @param T Temperature at the start of the increment
     * @param DT Temperature increment
     * @param Time Current time
     * @param DTime Time increment
     * @param Wm Total mechanical work
     * @param Wm_r Recoverable work
     * @param Wm_ir Irrecoverable work
     * @param Wm_d Dissipated work
     * @param ndi Number of direct stress components
     * @param nshr Number of shear stress components
     * @param start True if first increment
     * @param tnew_dt Suggested new time step ratio
     */
    void run(
        const std::string& umat_name,
        const arma::vec& Etot,
        const arma::vec& DEtot,
        arma::vec& sigma,
        arma::mat& Lt,
        arma::mat& L,
        const arma::mat& DR,
        int nprops,
        const arma::vec& props,
        int nstatev,
        arma::vec& statev,
        double T,
        double DT,
        double Time,
        double DTime,
        double& Wm,
        double& Wm_r,
        double& Wm_ir,
        double& Wm_d,
        int ndi,
        int nshr,
        bool start,
        double& tnew_dt,
        int tangent_mode = tangent_default
    );

    /**
     * @brief The thermomechanical face: run() on the mechanical state, then the heat of the
     * increment and the thermal derivatives of the dedicated thermomechanical kernels
     * (plastic_isotropic_T, plastic_kin_iso_T, Prony_Nfast_T), written once on the mechanisms.
     *
     * @p props is @c [rho, c_p, the MODUL stream] (configure_from_props at offset 2). The entropy
     * is \f$ \eta = c_0 \ln(\theta/\theta_0) + \boldsymbol{\alpha}:\boldsymbol{\sigma} \f$, \f$ c_0 = \rho c_p \f$,
     * the dissipation \f$ \Delta\gamma_{loc} \f$ the @c Wm_d of the increment (PlasticityMechanism::compute_work)
     * and the heat \f$ r = \Delta\gamma_{loc} - \bar\theta\Delta\eta \f$ (heat_source_increment()). The stress
     * derivative \f$ \partial\boldsymbol{\sigma}/\partial\theta = \tilde{\mathbf{q}} - \sum_l
     * \tilde{\boldsymbol{\kappa}}^l P_\theta^l \f$ with \f$ P_\theta = \hat{B}^{-1}(\partial\Phi/\partial\theta +
     * \partial\Phi/\partial\boldsymbol{\sigma}:\tilde{\mathbf{q}}) \f$ on the rows of the committed state, where
     * \f$ \mathbf{q} = -\mathbf{L}:\boldsymbol{\alpha} \f$ (plus the entropic stress rate \f$ (\omega/\theta_0)\,
     * \mathbf{T}_{iso}/f \f$ of a hyperelastic block) is the trial stress rate of a temperature move and
     * \f$ \tilde{\mathbf{q}} = \mathbf{M}^{-1}\mathbf{q} \f$, \f$ \tilde{\boldsymbol{\kappa}} = \mathbf{M}^{-1}\boldsymbol{\kappa} \f$
     * go through the \f$ \mathbf{M}^{-1} \f$ of the assembly (ContinuumTangent::L_tilde and kappa_tilde; the
     * identity for the continuum one, so the thermal rows are as consistent as the tangent for any elasticity block),
     * \f$ \hat{B}^{-1} \f$ and \f$ \mathbf{P}_\varepsilon \f$ from the assembly of @p tangent_mode: the one
     * compute_tangent() built for @p dSdE (the closest-point operator when that solve produced the
     * state, the algorithmic one otherwise), as the dedicated kernels share one assembly between the
     * tangent and the heat, so the flux and gradient vectors are those of that assembly (the committed
     * closest-point ingredients, or the caches of the last cutting-plane iterate); with no active
     * multiplier the sensitivities are zero. The continuum sensitivities are assembled at the
     * committed state for tangent_none and tangent_continuum, and when a multiplier row has no flow
     * Hessian (under tangent_none @p dSdE stays the elastic operator while the heat derivatives carry
     * the continuum sensitivities: consistent with neither, as the explicit mode of the dedicated
     * kernels); the heat derivatives through StrainMechanism::dissipation_sensitivity(), on the
     * stress of the dissipation and on the effective one (a damage mechanism). Each multiplier-carrying
     * mechanism owns one multiplier (StrainMechanism::committed_multiplier). The trial thermal
     * perturbation goes through the viscoelastic branches, \f$ -\mathbf{L}\,(\mathbf{I} -
     * \partial\tilde{\mathbf{E}}^v/\partial\boldsymbol{\varepsilon})\,\boldsymbol{\alpha} \f$ (the elastic one
     * under tangent_none, as PRONK_T), and the damage stress_map() maps it to the damaged stress as it
     * maps the tangent. Serves the linear elasticity blocks, plasticity mechanisms
     * (temperature-independent criteria, \f$ \partial\Phi/\partial\theta = 0 \f$), viscoelastic
     * mechanisms (inert rows, their dissipation from the branches) and the damage mechanism (the
     * trapezoid \f$ \tfrac12 (Y_n + Y_{n+1}) \Delta D \f$ and its derivatives on the effective stress).
     * A hyperelastic block adds its entropic part (ElasticityModule::configure_hyper_invariants):
     * \f$ \eta \mathrel{-}= (\omega/\theta_0)\,\bar{W} \f$, \f$ \partial\boldsymbol{\sigma}/\partial\theta \mathrel{+}=
     * (\omega/\theta_0)\,\mathbf{T}_{iso}/f \f$, \f$ \partial\eta/\partial\boldsymbol{\varepsilon} \mathrel{-}=
     * (\omega/\theta_0)\,\mathbf{T}_{iso}/f \f$ and \f$ \partial\eta/\partial\theta \mathrel{+}= (\omega/\theta_0)\,
     * \boldsymbol{\alpha}:\mathbf{T}_{iso}/f \f$, the stress of the block being
     * \f$ f(\theta)\,\mathbf{T}_{iso} + p_{vol}\mathbf{I} \f$. Composed with mechanisms, \f$ \bar{W} \f$ is
     * taken on the elastic strain \f$ \mathbf{H}_e = \boldsymbol{\varepsilon} - \boldsymbol{\varepsilon}^{in} -
     * \boldsymbol{\alpha}\,\Delta\theta \f$ at both ends of the increment (start_iso_energy) and its derivatives
     * go through the chain \f$ d\bar{W} = \mathbf{T}_{iso}:d\mathbf{H}_e \f$, \f$ d\mathbf{H}_e = \mathbf{L}^{-1}
     * (d\boldsymbol{\sigma}_{eff} - (\omega/\theta_0)\,\mathbf{T}_{iso}/f\,d\theta) \f$ with the tangents of the
     * effective stress of this assembly (\f$ \mathbf{L} \f$ the block's tangent at the committed state), so the
     * inelastic strain of every mechanism enters as it enters the stress; a reference temperature
     * \f$ \theta_0 \le 0 \f$ is refused (std::invalid_argument). A step cut of run() returns the start state
     * with a zero heat. @p Wt and @p Wt_r accumulate \f$ \bar\theta\Delta\eta \f$ as the
     * dedicated kernels, @p Wt_ir stays 0 (all three reset on @p start). The other arguments are those of run().
     */
    void run_T(
        const arma::vec& Etot,
        const arma::vec& DEtot,
        arma::vec& sigma,
        double& r,
        arma::mat& dSdE,
        arma::vec& dSdT,
        arma::vec& drdE,
        double& drdT,
        const arma::mat& DR,
        int nprops,
        const arma::vec& props,
        int nstatev,
        arma::vec& statev,
        double T,
        double DT,
        double Time,
        double DTime,
        double& Wm,
        double& Wm_r,
        double& Wm_ir,
        double& Wm_d,
        double& Wt,
        double& Wt_r,
        double& Wt_ir,
        int ndi,
        int nshr,
        bool start,
        double& tnew_dt,
        int tangent_mode = tangent_default
    );

private:
    /**
     * @brief Perform return mapping algorithm
     *
     * The dispatcher of the local integration:
     * 1. Computes elastic prediction (trial stress)
     * 2. Evaluates constraint functions (Phi) from all mechanisms
     * 3. An admissible trial state (Phi <= 0 on every row) is committed at
     *    once — Ds = 0, the rows without multipliers (damage) updated, the
     *    stress refreshed — the same elastic guard for every integrator
     * 4. Otherwise hands the rows to return_mapping_cpp() (closest point,
     *    tangent_mode == tangent_closest_point and every multiplier row has
     *    that form) or to return_mapping_ccp() (cutting plane), both adapters
     *    over the integrators of return_mapping.hpp
     *
     * The cutting-plane loop's incremental update is kept deliberately
     * over a total-multiplier backward-Euler refresh inside the loop: the
     * refresh at a lagged stress is non-contractive for curved criteria at
     * large increments (\f$ \Delta s\,\mathbf{n}:\mathbf{L}:\mathbf{n} /
     * \sigma_Y > 1 \f$ — traced as a period-2 limit cycle on DFA and
     * divergence on Hill power-law where CCP converges); solving state and
     * stress simultaneously is what the closest-point branch does.
     *
     * By the reference CCP convention a finite unconverged-at-maxiter state
     * is still committed (the damage row in particular is integrated
     * explicitly and never drives the FB error to precision_); run() rejects
     * only unusable states with a step cut (see its reject block).
     *
     * "Every multiplier row has the closest-point form" = every mechanism
     * with carries_multipliers() answers supports_closest_point(); otherwise
     * (Tresca or Drucker row) the
     * cutting-plane loop runs under mode 3 too and compute_tangent returns
     * the algorithmic operator — the documented degradation. A hyperelastic
     * block is handed to the helper as its elastic response (evaluated at
     * every iterate), so it is integrated exactly too.
     *
     * @param Etot Total strain at start of increment
     * @param DEtot Strain increment
     * @param sigma Output: stress at end of increment
     * @param T_init Reference temperature
     * @param T Temperature at the start of the increment
     * @param DT Temperature increment
     * @param DTime Time increment
     * @param ndi Number of direct stress components
     * @param nshr Number of shear stress components
     * @param Ds_total Output: converged multiplier increments
     * @param tangent_mode selects the closest-point branch (tangent_closest_point)
     * @return false only when the closest-point solve did not converge (the
     *         caller cuts the step); the cutting-plane loop always returns true
     *
     * @see Fischer_Burmeister_m() in num_solve.hpp
     */
    bool return_mapping(
        const arma::vec& Etot,
        const arma::vec& DEtot,
        arma::vec& sigma,
        double T_init,
        double T,
        double DT,
        double DTime,
        int ndi,
        int nshr,
        arma::vec& Ds_total,
        int tangent_mode
    );


    /// Phase 1 of an iterate: every mechanism's constraints at the current effective stress,
    /// into the row slots of @p Phi / @p Y_crit (populates the caches assemble_jacobian reads).
    void evaluate_constraints(const arma::vec& Etot_end, double DTime,
                              arma::vec& Phi, arma::vec& Y_crit);

    /**
     * @brief Cutting-plane integration of all rows over the mechanisms' incremental
     *        update (modes 0/1/2, and mode 3 when a row has no closest-point form).
     *
     * Adapter over cutting_plane_return_mapping(): compute_constraints() ->
     * constraints, assemble_jacobian() -> jacobian, update() -> update,
     * refresh_stress() -> refresh, consistency_residual() -> consistency. The
     * entering Phi / Y_crit are those of return_mapping's trial evaluation; an
     * unconverged-at-maxiter state is committed (reference CCP convention).
     *
     * @param iter0 1 when the admissible-trial pass of return_mapping ran and a
     *        damage row moved the state (it counts as the first iterate), else 0
     */
    void return_mapping_ccp(
        const arma::vec& Etot_end,
        double DT_init,
        double DT,
        double DTime,
        int ndi,
        int nshr,
        arma::vec& Phi,
        arma::vec& Y_crit,
        arma::vec& sigma,
        arma::vec& Ds_total,
        int iter0
    );

    /**
     * @brief Closest-point projection of the multiplier-carrying mechanisms
     *        (tangent_mode == tangent_closest_point).
     *
     * Calls the StrainMechanism overload of closest_point_return_mapping()
     * (declared below) on mechanisms_, with the hyperelastic block as the
     * helper's elastic response when the stiffness is not constant. Mechanisms
     * without multiplier rows (viscoelastic
     * branches, damage) are evaluated once at the converged effective stress
     * afterwards (compute_constraints + update): the fixed point the cutting-plane
     * loop converges to under strain equivalence. The committed stress is
     * recomputed from the refreshed state (refresh_stress), so the (sigma, state)
     * pair is self-consistent; the converged solve is kept in cpp_result_ for
     * compute_tangent().
     *
     * Precondition: the elastic prediction has run (sigma_eff_ is the trial
     * effective stress, L_cur_ the elastic operator, every mechanism at its
     * start state) and @p Y_crit holds the rows' normalisations from that
     * evaluation. return_mapping's elastic guard normally keeps an admissible
     * trial away from here; one that still arrives (damage fixed point not
     * settled on the first pass) is caught by the helper's own guard.
     *
     * @return false when the solve did not converge (nothing committed; the
     *         caller restores the start state and cuts the step)
     */
    bool return_mapping_cpp(
        const arma::vec& Etot_end,
        double DT_init,
        double DTime,
        int ndi,
        int nshr,
        const arma::vec& Y_crit,
        arma::vec& sigma,
        arma::vec& Ds_total
    );

    /**
     * @brief Recompute @p sigma and L_cur_ from the mechanisms' current state.
     *
     * The elastic strain is the total minus the thermal and the inelastic
     * parts; stiffness_reduction() is the multiplicative CDM (1-D) factor —
     * without it the stress ignores damage entirely while the tangent is
     * softened (inconsistent Newton, unsoftened response).
     *
     * @param Etot_end total strain at the end of the increment
     * @param DT_init temperature rise since the reference at the evaluated
     *        state: T + DT - T_init at the end of the increment (T is the
     *        start-of-increment temperature, as in the legacy kernels)
     * @param ndi number of direct stress components
     * @param nshr number of shear stress components
     * @param sigma Output: stress
     */
    void refresh_stress(const arma::vec& Etot_end, double DT_init, int ndi,
                        int nshr, arma::vec& sigma);

    /**
     * @brief Isochoric potential \f$ \bar{W} \f$ of an entropic hyperelastic block (\f$ \omega \ne 0 \f$)
     *        at the START state of the increment.
     *
     * The entropy of such a block carries \f$ -(\omega/\theta_0)\,\bar{W} \f$ and the heat of run_T() is
     * \f$ r = \Delta\gamma_{loc} - \theta_{n+1}\,(\eta_{n+1} - \eta_n) \f$, so \f$ \bar{W} \f$ is needed at both ends of
     * the increment. The end value is that of the committed state (ElasticityModule::W_iso); the start
     * one is not a state variable, and is rebuilt here from the start state: the elastic strain
     * \f$ \mathbf{H}_e = \boldsymbol{\varepsilon}_n - \boldsymbol{\alpha}\,(\theta_n - \theta_0) - \boldsymbol{\varepsilon}^{in}_n \f$
     * (the mechanisms unpacked from @p statev and rotated with @p DR as run() does), then
     * ElasticityModule::iso_energy (no stress, no tangent). A two-slot memo avoids the evaluation when
     * the state is the end state of the last run_T() (a sequential path) or the same start again
     * (the iterations of a global Newton).
     *
     * @param Etot total strain at the start of the increment
     * @param DR rotation increment
     * @param T temperature at the start of the increment
     * @param nstatev number of state variables
     * @param statev state variables at the start of the increment
     * @param start whether this is the first increment (@p T is then the reference temperature)
     * @return \f$ \bar{W} \f$ at the start state (unscaled by \f$ f(\theta) \f$)
     */
    double start_iso_energy(const arma::vec& Etot, const arma::mat& DR, double T, int nstatev, const arma::vec& statev,
                            bool start);

    /**
     * @brief Compute the tangent modulus.
     *
     * tangent_none (0): no assembly — Lt stays the elastic operator
     * (explicit integration).
     *
     * tangent_continuum (1): each mechanism applies its continuum
     * tangent_contribution() in composition order (pre-2.0 mode 0).
     *
     * tangent_algorithmic (2): mechanisms exposing a flow Hessian
     * (dLambda_dsigma() != nullptr, stress-dependent Phi) are assembled
     * together through assemble_algorithmic_tangent() — the Simo–Hughes
     * consistent operator of the coupled sub-system, built from the converged
     * local Jacobian \f$ \hat{B} = -B \f$ and the mechanism caches. The
     * remaining mechanisms (Prony viscoelasticity, scalar damage — flows
     * independent of stress) keep their continuum contribution, applied on
     * top in composition order, exactly as in the continuum mode. With no
     * active multiplier (Ds <= iota on every row) the assembly would mask
     * every mechanism and return L: it is skipped, Lt is the elastic operator
     * with the damage / total-strain maps.
     *
     * tangent_closest_point (3): when return_mapping_cpp() produced the state,
     * cpp_consistent_tangent() on its converged ingredients — the exact
     * Jacobian of the discrete update (symmetric for isotropic / Prager
     * hardening, not for Armstrong-Frederick / Chaboche); the mechanisms
     * without multiplier rows add their continuum contribution as in mode 2.
     * When the closest-point branch did not run (see return_mapping), the
     * algorithmic operator.
     *
     * The assembly of modes 2 and 3 (sensitivities, rows, flux and gradient vectors) is kept in
     * ct_ for run_T; the other paths invalidate it.
     *
     * @param sigma Current (converged) stress
     * @param Ds_total Total multiplier increments
     * @param Lt Output: tangent modulus
     * @param tangent_mode tangent_* constant (parameter.hpp): 0 = none
     *        (Lt = elastic L), 1 = continuum, 2 = algorithmic (Simo–Hughes),
     *        3 = closest-point
     */
    void compute_tangent(
        const arma::vec& sigma,
        const arma::vec& Ds_total,
        arma::mat& Lt,
        int tangent_mode = tangent_default
    );

    /**
     * @brief Right-multiply @p Lt by every mechanism's total_strain_map() (chain rule for
     *        inelastic strains driven by the total strain alone).
     */
    void apply_total_strain_maps(arma::mat& Lt) const;


    /**
     * @brief Assemble the local multiplier Jacobian B (phases 2 and 3 of the
     * return mapping) from the mechanism caches at the current state.
     * Shared by the FB loop and the mode-1 tangent assembly.
     */
    void assemble_jacobian(
        const arma::vec& sigma,
        double DT,
        arma::mat& B
    );

    /**
     * @brief Product of the mechanisms' stiffness-reduction factors (CDM
     * (1-D) scaling) applied to the elastic stress prediction. 1 when no
     * damage-type mechanism is present.
     */
    [[nodiscard]] double stiffness_reduction() const;
};

/**
 * @brief UMAT function for modular constitutive model
 *
 * Standard UMAT interface for the modular constitutive model.
 * Can be registered in umat_smart.cpp for dispatch.
 *
 * @p kinematic_form is the one argument past that interface. Under KinematicForm::total the
 * strain is \f$ \ln\mathbf{U} \f$ in reference components (DR is the identity) and @p sigma is
 * its dual stress \f$ \mathbf{T} \f$; only a hyperelastic elasticity block reads it
 * (ElasticityModule::evaluate). @p ncp, the NCPMethod code of the run (state_variables::ncp),
 * selects the complementarity function of the cutting plane (ModularUMAT::set_ncp).
 *
 * Each thread keeps a few configured ModularUMAT instances, keyed on (props bit for bit,
 * nstatev, kinematic_form) and reused while that configuration recurs; the state is
 * always restored from @p statev, so the result is that of a fresh instance. An instance
 * whose run() throws is discarded.
 */
void umat_modular(
    const std::string& umat_name,
    const arma::vec& Etot,
    const arma::vec& DEtot,
    arma::vec& sigma,
    arma::mat& Lt,
    arma::mat& L,
    const arma::mat& DR,
    const int& nprops,
    const arma::vec& props,
    const int& nstatev,
    arma::vec& statev,
    const double& T,
    const double& DT,
    const double& Time,
    const double& DTime,
    double& Wm,
    double& Wm_r,
    double& Wm_ir,
    double& Wm_d,
    const int& ndi,
    const int& nshr,
    const bool& start,
    double& tnew_dt,
    const int& tangent_mode = tangent_default,
    const KinematicForm& kinematic_form = KinematicForm::rate,
    const int& ncp = 0
);

/**
 * @brief Thermomechanical UMAT function of the modular model (ModularUMAT::run_T), the
 * interface of the `_T` kernels: @p props is @c [rho, c_p, the MODUL stream], @p kinematic_form
 * the reading of the strain and stress as umat_modular (under KinematicForm::total the strain is
 * \f$ \ln\mathbf{U} \f$ and @p sigma its dual \f$ \mathbf{T} \f$, read by a hyperelastic block; the
 * thermal derivatives are those of that reading, mapped by the finite box of select_umat_T),
 * @p ncp the NCPMethod code of the run. Each thread keeps its configured instances as umat_modular
 * does, keyed on (props bit for bit, nstatev, form); the state is always restored from @p statev.
 */
void umat_modular_T(
    const arma::vec& Etot,
    const arma::vec& DEtot,
    arma::vec& sigma,
    double& r,
    arma::mat& dSdE,
    arma::vec& dSdT,
    arma::vec& drdE,
    double& drdT,
    const arma::mat& DR,
    const int& nprops,
    const arma::vec& props,
    const int& nstatev,
    arma::vec& statev,
    const double& T,
    const double& DT,
    const double& Time,
    const double& DTime,
    double& Wm,
    double& Wm_r,
    double& Wm_ir,
    double& Wm_d,
    double& Wt,
    double& Wt_r,
    double& Wt_ir,
    const int& ndi,
    const int& nshr,
    const bool& start,
    double& tnew_dt,
    const int& tangent_mode = tangent_default,
    const KinematicForm& kinematic_form = KinematicForm::rate,
    const int& ncp = 0
);

/**
 * @brief Closest-point return mapping over StrainMechanism rows.
 *
 * Adapter from the typed interface to closest_point_return_mapping(): the rows of the
 * mechanisms that carry multipliers become the helper's callbacks (compute_constraints /
 * refresh_state / closest_point_ingredients / K_cross), the others are skipped (the caller
 * evaluates them at the converged stress). Shared by ModularUMAT::return_mapping_cpp() and the
 * dedicated kernels, which instantiate the matching PlasticityMechanism on their own props and
 * state instead of re-deriving the backward-Euler algebra.
 *
 * @param sigma_tr   elastic trial stress (6)
 * @param L          elastic tangent at the trial (6x6)
 * @param mechanisms all mechanisms, at their START state (set_start() done)
 * @param offsets    row offset of each mechanism in @p Ds_total / @p Y_crit
 * @param[in,out] Ds_total multipliers of every row; the solved rows are written on success
 * @param Y_crit     row normalisations (every row), as evaluated at the trial
 * @param hooks      caller-side members only (elastic_response / eps_el_tr for a nonlinear
 *                   elastic block); the state hooks are built here
 * @param control    iteration controls
 * @return the helper's result (converged flag; the mechanisms hold the refreshed state and
 *         their ClosestPointIngredients at the converged iterate)
 */
ReturnMappingResult closest_point_return_mapping(
    const arma::vec& sigma_tr,
    const arma::mat& L,
    const std::vector<StrainMechanism*>& mechanisms,
    const std::vector<int>& offsets,
    arma::vec& Ds_total,
    const arma::vec& Y_crit,
    ReturnStateHooks hooks = {},
    const ReturnMappingControl& control = {});

/**
 * @brief Number of statev the modular engine claims for a MODUL props stream
 *        (ModularUMAT::required_nstatev), without running the law.
 * @param props the MODUL stream, with [rho, c_p] in front when @p thermomechanical
 */
int modular_required_nstatev(const arma::vec& props, const bool& thermomechanical);

} // namespace simcoon
