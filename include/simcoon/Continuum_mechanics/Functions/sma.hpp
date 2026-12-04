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
 * @file sma.hpp
 * @brief Constitutive functions shared by the unified SMA laws (SMA*, SMR*, mechanical and
 *        thermomechanical): forward flow direction, transformation hardening, complementarity option.
 */

#pragma once

#include <string>
#include <armadillo>
#include <simcoon/Simulation/Maths/num_solve.hpp>

namespace simcoon {

/**
 * @brief Forward-transformation strain-flow direction of the unified SMA
 * models: \f$ \boldsymbol{\Lambda}^{TF}(\boldsymbol{\sigma}) =
 * H_{cur}(\boldsymbol{\sigma})\, \partial_\sigma \sigma^{Drucker} \f$ with the
 * exponential \f$ H_{cur} \f$ envelope.
 *
 * Shared by the unified SMA kernels (SMA*, SMR*, mechanical and thermomechanical).
 */
arma::vec sma_transformation_flow(const arma::vec &s, const double &sigmacrit, const double &Hmin,
                                  const double &Hmax, const double &k1, const bool &aniso_criteria,
                                  const arma::vec &DFA_params, const double &prager_b, const double &prager_n);

/**
 * @brief The complementarity function of a unified SMA kernel, checked against its integrator.
 *
 * The semi-smooth functions (ncp_is_semismooth: @c min, @c active_set) need the closest point:
 * their step sends a multiplier back to zero, which the cutting plane cannot undo since it adds
 * the transformation strain of every iterate to \f$ \boldsymbol{\varepsilon}^T \f$ and the
 * dissipated work to the increment (the reason MODUL refuses them with an Armstrong-Frederick
 * back stress). The closest point rebuilds the state from the start values at every iterate.
 *
 * @param ncp NCPMethod code (ncp_method_of)
 * @param tangent_mode kernel tangent code (parameter.hpp)
 * @param where the kernel, for the error message
 * @return the method
 * @throw std::invalid_argument for an unknown code, or a semi-smooth function under the cutting plane
 */
NCPMethod sma_ncp_method(const int &ncp, const int &tangent_mode, const std::string &where);

/// The transformation hardening functions of a unified SMA law and their slopes (sma_hardening()).
struct SMAHardening {
    double F = 0.;    ///< \f$ H_f^F \f$
    double R = 0.;    ///< \f$ H_f^R \f$
    double dF = 0.;   ///< \f$ \mathrm{d}H_f^F/\mathrm{d}\xi \f$
    double dR = 0.;   ///< \f$ \mathrm{d}H_f^R/\mathrm{d}\xi \f$
};

/**
 * @brief Smooth hardening functions of the unified SMA laws at \f$ \xi \f$ clamped to \f$ [0,1] \f$,
 *        slopes zero outside \f$ (0,1) \f$: one definition for every loop of both faces.
 *
 * \f[
 * H_f^F = \tfrac12 a_1\left(1 + \bar\xi^{n_1} - (1-\bar\xi)^{n_2}\right) + a_3, \qquad
 * H_f^R = \tfrac12 a_2\left(1 + \bar\xi^{n_3} - (1-\bar\xi)^{n_4}\right) - a_3, \qquad
 * \bar\xi = \min(\max(\xi, 0), 1)
 * \f]
 * (\f$ a_1\bar\xi + a_3 \f$, \f$ a_2\bar\xi - a_3 \f$ when both exponents are 1). The Lagrange
 * penalties alone hold \f$ \xi \f$ in \f$ [0,1] \f$; outside, the hardening is the C0 continuation of its
 * value at the bound (the hardening energy of a full cycle closes on \f$ [0,1] \f$ only, through
 * \f$ a_3 \f$), and a fractional power is NaN there. The kinks at the bounds make the local residual
 * piecewise C1.
 */
SMAHardening sma_hardening(const double &xi, const double &a1, const double &a2, const double &a3,
                           const double &n1, const double &n2, const double &n3, const double &n4);

/// Smooth activation of the martensite reorientation and its slope (sma_reo_activation()).
struct SMAReoActivation {
    double g = 0.;    ///< \f$ g(\xi) \f$
    double dg = 0.;   ///< \f$ \mathrm{d}g/\mathrm{d}\xi \f$
};

/**
 * @brief Smooth activation of the reorientation with the martensitic fraction,
 *        \f$ g(\xi) = 1 - \exp(-\bar\xi/\xi_c) \f$ with \f$ \bar\xi = \max(\xi, 0) \f$.
 *
 * The reorientation criterion of the laws with reorientation is
 * \f$ \Phi^{Reo} = g(\xi)\,\mathrm{Prager}(\boldsymbol{\sigma}_{eff}) - Y^{Reo} \f$: the activation stress
 * \f$ Y^{Reo}/g(\xi) \f$ is infinite in pure austenite and tends to \f$ Y^{Reo} \f$ within a few
 * \f$ \xi_c \f$, as the smooth exponential functions of the transformation (\f$ H_{cur} \f$). Written as a
 * factor of the criterion rather than of the threshold, \f$ \Phi^{Reo} \f$ and its slopes stay bounded
 * as \f$ \xi \to 0 \f$ (\f$ \Phi^{Reo} = -Y^{Reo} \f$, \f$ g' = 1/\xi_c \f$).
 * @param xi martensitic fraction
 * @param xi_c activation fraction \f$ \xi_c > 0 \f$
 */
SMAReoActivation sma_reo_activation(const double &xi, const double &xi_c);

/// Default activation fraction \f$ \xi_c \f$ of the reorientation, when the props do not give it.
constexpr double sma_reo_activation_fraction_default = 0.05;

/**
 * @brief The activation fraction \f$ \xi_c \f$ of the reorientation: the optional prop at @p index,
 *        sma_reo_activation_fraction_default when the props stop before it.
 * @throw std::invalid_argument when the prop is given and not strictly positive
 */
double sma_reo_activation_fraction(const arma::vec &props, const int &index, const std::string &where);

/// Transformation threshold of a unified SMA law read from its props (sma_dissipation_limit()).
struct SMADissipationLimit {
    double D = 0.;             ///< stress sensitivity \f$ D \f$ of the threshold, negative when \f$ C_M < C_A \f$
    double Y0t = 0.;           ///< threshold at zero stress \f$ Y_0^t \f$
    double sigma_limit = 0.;   ///< \f$ \sigma^* \f$, infinite when \f$ D \geq 0 \f$
};

/**
 * @brief Mises stress \f$ \sigma^* \f$ at which the forward transformation threshold vanishes.
 *
 * The dissipation of the forward transformation is \f$ Y^t_F\,\Delta\xi^F \f$ with
 * \f[
 * Y^t_F(\bar\sigma) = Y_0^t + D\,H_{cur}(\bar\sigma)\,\bar\sigma, \qquad
 * H_{cur}(\bar\sigma) = H_{min} + (H_{max}-H_{min})\left(1 - e^{-k_1 \langle \bar\sigma - \sigma_{crit} \rangle}\right)
 * \f]
 * When \f$ C_M < C_A \f$ the forward and reverse transformation lines of the phase diagram converge
 * with the stress, \f$ D < 0 \f$ and \f$ Y^t_F \f$ decreases: beyond \f$ \sigma^* \f$, root of
 * \f$ Y^t_F(\sigma^*) = 0 \f$, the lines have crossed and the dissipation is negative.
 * \f$ H_{cur}\bar\sigma \f$ is monotone, the root is unique (bisection); \f$ \sigma^* \geq -Y_0^t/(D\,H_{max}) \f$.
 *
 * @return \f$ \sigma^* \f$; infinity when \f$ D \geq 0 \f$ or \f$ H_{cur} \equiv 0 \f$, 0 when \f$ Y_0^t \leq 0 \f$
 */
double sma_dissipation_limit_stress(const double &Y0t, const double &D, const double &Hmin, const double &Hmax,
                                    const double &k1, const double &sigmacrit);

/**
 * @brief \f$ D \f$, \f$ Y_0^t \f$ and \f$ \sigma^* \f$ of a unified SMA law from its props, without running it.
 *
 * Same expressions as the initialisation of the kernels (statev 12 and 16). Meant to be called once
 * per material before a simulation, to warn when \f$ D < 0 \f$ that the law is admissible below
 * \f$ \sigma^* \f$ only; the kernels stop the computation beyond (sma_check_dissipation()).
 *
 * @param umat_name SMADI, SMADC, SMAAI, SMAAC, SMRDI, SMRDC, SMRAI or SMRAC
 * @param props props of the law
 * @param thermomechanical true for the props of the thermomechanical kernels (rho, c_pA, c_pM first)
 * @throw std::invalid_argument for another name or too few props
 */
SMADissipationLimit sma_dissipation_limit(const std::string &umat_name, const arma::vec &props,
                                          const bool &thermomechanical = false);

/**
 * @brief Refuses a state where an active transformation dissipates a negative energy.
 *
 * Thresholds at the converged state: \f$ Y^t_F = Y_0^t + D\,H_{cur}\,\bar\sigma \f$ and
 * \f$ Y^t_R = Y_0^t + D\,\boldsymbol{\sigma}:\bar{\boldsymbol{\varepsilon}}^T \f$. The dissipation of a
 * mechanism is its threshold times its multiplier, so \f$ \Delta\xi > 0 \f$ with \f$ Y^t \leq 0 \f$
 * violates the second principle. Only reachable when \f$ D < 0 \f$ (\f$ C_M < C_A \f$): the kernels
 * call it under that condition, when their local solve has converged. The state is a trial of the
 * calling solver, not necessarily its converged increment: the exception asks for a step cut, and
 * is an error only at the minimal increment (solver) or for the host to decide (sim.umat: StepCut).
 *
 * @param where the kernel, for the error message
 * @param sigma converged stress
 * @param ETMean mean transformation strain \f$ \bar{\boldsymbol{\varepsilon}}^T \f$ of the converged state
 * @param Ds multipliers of the increment (forward, reverse)
 * @throw exception_inadmissible_trial naming the mechanism, the stress, the threshold and \f$ \sigma^* \f$
 */
void sma_check_dissipation(const std::string &where, const arma::vec &sigma, const arma::vec &ETMean,
                           const arma::vec &Ds, const double &Y0t, const double &D, const double &Hmin,
                           const double &Hmax, const double &k1, const double &sigmacrit);

} // namespace simcoon
