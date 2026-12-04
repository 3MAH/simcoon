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

///@file sma.cpp
///@brief Constitutive functions shared by the unified SMA laws

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <armadillo>
#include <simcoon/exception.hpp>
#include <simcoon/parameter.hpp>
#include <simcoon/Continuum_mechanics/Functions/contimech.hpp>
#include <simcoon/Continuum_mechanics/Functions/constitutive.hpp>
#include <simcoon/Continuum_mechanics/Functions/criteria.hpp>
#include <simcoon/Simulation/Maths/num_solve.hpp>
#include <simcoon/Continuum_mechanics/Functions/sma.hpp>

namespace simcoon {

arma::vec sma_transformation_flow(const arma::vec &s, const double &sigmacrit, const double &Hmin,
                                  const double &Hmax, const double &k1, const bool &aniso_criteria,
                                  const arma::vec &DFA_params, const double &prager_b, const double &prager_n) {
    double sstar = Mises_stress(s) - sigmacrit;
    if (sstar < 0.) {
        sstar = 0.;
    }
    const double Hc = Hmin + (Hmax - Hmin) * (1. - std::exp(-1. * k1 * sstar));
    const CriterionResponse dr = aniso_criteria ? Drucker_ani_stress_response(s, DFA_params, prager_b, prager_n, 1)
                                                : Drucker_stress_response(s, prager_b, prager_n, 1);
    return Hc * dr.df;
}

NCPMethod sma_ncp_method(const int &ncp, const int &tangent_mode, const std::string &where) {
    const NCPMethod method = ncp_method_of(ncp, where);
    if (ncp_is_semismooth(method) && !integrates_closest_point(tangent_mode)) {
        throw std::invalid_argument(where + ": ncp='min' / 'active_set' need integrator='closest_point' "
                                    "(the cutting plane keeps the transformation strain of its iterates)");
    }
    return method;
}

SMAHardening sma_hardening(const double &xi, const double &a1, const double &a2, const double &a3,
                           const double &n1, const double &n2, const double &n3, const double &n4) {
    const double x = std::min(std::max(xi, 0.), 1.);
    const bool inside = (xi > 0.) && (xi < 1.);
    SMAHardening h;
    if ((n1 == 1.) && (n2 == 1.)) {
        h.F = a1*x + a3;
        h.dF = inside ? a1 : 0.;
    }
    else {
        h.F = 0.5*a1*(1. + std::pow(x, n1) - std::pow(1. - x, n2)) + a3;
        h.dF = inside ? 0.5*a1*(n1*std::pow(xi, n1 - 1.) + n2*std::pow(1. - xi, n2 - 1.)) : 0.;
    }
    if ((n3 == 1.) && (n4 == 1.)) {
        h.R = a2*x - a3;
        h.dR = inside ? a2 : 0.;
    }
    else {
        h.R = 0.5*a2*(1. + std::pow(x, n3) - std::pow((1. - x), n4)) - a3;
        h.dR = inside ? 0.5*a2*(n3*std::pow(xi, n3 - 1.) + n4*std::pow(1. - xi, n4 - 1.)) : 0.;
    }
    return h;
}

SMAReoActivation sma_reo_activation(const double &xi, const double &xi_c) {
    const double e = std::exp(-1.*std::max(xi, 0.)/xi_c);
    SMAReoActivation a;
    a.g = 1. - e;
    a.dg = e/xi_c;   // right slope at xi <= 0: keeps the coupling of the onset
    return a;
}

double sma_reo_activation_fraction(const arma::vec &props, const int &index, const std::string &where) {
    if (index < 0 || static_cast<arma::uword>(index) >= props.n_elem) return sma_reo_activation_fraction_default;
    const double xi_c = props(index);
    if (!(xi_c > 0.)) {
        std::ostringstream msg;
        msg << where << ": the activation fraction of the reorientation (props[" << index
            << "]) must be strictly positive, got " << xi_c;
        throw std::invalid_argument(msg.str());
    }
    return xi_c;
}

namespace {

double sma_Hcur(const double &sig_eq, const double &Hmin, const double &Hmax, const double &k1, const double &sigmacrit) {
    return Hmin + (Hmax - Hmin)*(1. - std::exp(-1.*k1*std::max(sig_eq - sigmacrit, 0.)));
}

} // namespace

double sma_dissipation_limit_stress(const double &Y0t, const double &D, const double &Hmin, const double &Hmax,
                                    const double &k1, const double &sigmacrit) {
    const double inf = std::numeric_limits<double>::infinity();
    if (D >= 0.) return inf;
    if (Y0t <= 0.) return 0.;
    auto Yt = [&](const double &s) { return Y0t + D*sma_Hcur(s, Hmin, Hmax, k1, sigmacrit)*s; };
    double lo = 0.;
    double hi = std::max(sigmacrit, 1.);
    for (int n = 0; Yt(hi) > 0.; n++) {
        if (n == 200) return inf;
        lo = hi;
        hi *= 2.;
    }
    for (int n = 0; (n < 200) && (hi - lo > 1.E-12*hi); n++) {
        const double mid = 0.5*(lo + hi);
        if (Yt(mid) > 0.) lo = mid;
        else              hi = mid;
    }
    return 0.5*(lo + hi);
}

SMADissipationLimit sma_dissipation_limit(const std::string &umat_name, const arma::vec &props,
                                          const bool &thermomechanical) {
    bool cubic_elasticity = false;
    if ((umat_name == "SMADI") || (umat_name == "SMAAI") || (umat_name == "SMRDI") || (umat_name == "SMRAI")) {
        cubic_elasticity = false;
    }
    else if ((umat_name == "SMADC") || (umat_name == "SMAAC") || (umat_name == "SMRDC") || (umat_name == "SMRAC")) {
        cubic_elasticity = true;
    }
    else {
        throw std::invalid_argument("sma_dissipation_limit: " + umat_name + " is not a unified SMA law "
                                    "(valid: SMADI, SMADC, SMAAI, SMAAC, SMRDI, SMRDC, SMRAI, SMRAC)");
    }
    const arma::uword first = thermomechanical ? 3 : 0;
    const arma::uword offset = first + (cubic_elasticity ? 7 : 5);
    if (props.n_elem < offset + 17) {
        throw std::invalid_argument("sma_dissipation_limit: " + umat_name + " needs at least "
                                    + std::to_string(offset + 17) + " props, got " + std::to_string(props.n_elem));
    }
    const int flagT = props(first);
    const double S_A = cubic_elasticity ? M_cubic(props(first + 1), props(first + 3), props(first + 5), "EnuG")(0,0)
                                        : M_iso(props(first + 1), props(first + 3), "Enu")(0,0);
    const double S_M = cubic_elasticity ? M_cubic(props(first + 2), props(first + 4), props(first + 6), "EnuG")(0,0)
                                        : M_iso(props(first + 2), props(first + 4), "Enu")(0,0);
    const double Hmin = props(offset + 2);
    const double Hmax = props(offset + 3);
    const double k1 = props(offset + 4);
    const double sigmacrit = props(offset + 5);
    const double C_A = props(offset + 6);
    const double C_M = props(offset + 7);
    const double Ms0 = props(offset + 8);
    const double Mf0 = props(offset + 9);
    const double As0 = props(offset + 10);
    const double Af0 = props(offset + 11);
    const double n1 = props(offset + 12);
    const double n2 = props(offset + 13);
    const double n3 = props(offset + 14);
    const double n4 = props(offset + 15);
    const double sigmacaliber = props(offset + 16);

    const double sigmastar = (sigmacaliber > sigmacrit) ? sigmacaliber - sigmacrit : 0.;
    const double Hcurstar = Hmin + (Hmax - Hmin)*(1. - std::exp(-k1*sigmastar));
    if (Hcurstar <= 1E-12) {
        throw std::runtime_error("sma_dissipation_limit: degenerate Hcurstar <= 0; "
                                 "check Hmin/Hmax/k1/sigmacaliber parameters.");
    }
    const double dHcurstar = (Hmax - Hmin)*k1*std::exp(-k1*sigmastar);
    const double rhoDs0 = -2.*C_M*C_A*(Hcurstar + sigmacaliber*(dHcurstar + (S_M-S_A)))/(C_M+C_A);

    double MsSmooth = Ms0;
    double MfSmooth = Mf0;
    double AsSmooth = As0;
    double AfSmooth = Af0;
    if (flagT == 0) {
        MsSmooth = 0.5*Ms0*(1.+ (n1+1)*std::pow(2.,-n1) + (n2-1)*std::pow(2.,-n2))/(n1*std::pow(2.,-n1) + n2*std::pow(2.,-n2)) + 0.5*Mf0*(-1.+ (n1-1)*std::pow(2.,-n1) + (n2+1)*std::pow(2.,-n2))/(n1*std::pow(2.,-n1) + n2*std::pow(2.,-n2));
        MfSmooth = 0.5*Ms0*(-1.+ (n1+1)*std::pow(2.,-n1) + (n2-1)*std::pow(2.,-n2))/(n1*std::pow(2.,-n1) + n2*std::pow(2.,-n2)) + 0.5*Mf0*(1.+ (n1-1)*std::pow(2.,-n1) + (n2+1)*std::pow(2.,-n2))/(n1*std::pow(2.,-n1) + n2*std::pow(2.,-n2));
        AsSmooth = 0.5*As0*(1.+ (n3-1)*std::pow(2.,-n3) + (n4+1)*std::pow(2.,-n4))/(n3*std::pow(2.,-n3) + n4*std::pow(2.,-n4)) + 0.5*Af0*(-1.+ (n3+1)*std::pow(2.,-n3) + (n4-1)*std::pow(2.,-n4))/(n3*std::pow(2.,-n3) + n4*std::pow(2.,-n4));
        AfSmooth = 0.5*As0*(-1.+ (n3-1)*std::pow(2.,-n3) + (n4+1)*std::pow(2.,-n4))/(n3*std::pow(2.,-n3) + n4*std::pow(2.,-n4)) + 0.5*Af0*(1.+ (n3+1)*std::pow(2.,-n3) + (n4-1)*std::pow(2.,-n4))/(n3*std::pow(2.,-n3) + n4*std::pow(2.,-n4));
    }
    const double a1 = rhoDs0*(MfSmooth - MsSmooth);
    const double a2 = rhoDs0*(AsSmooth - AfSmooth);
    const double a3 = -0.25*a1*(1 + 1./(n1 + 1.) - 1./(n2 + 1.))+0.25*a2*(1. + 1./(n3 + 1.) - 1./(n4 + 1.));

    SMADissipationLimit lim;
    lim.D = (C_M-C_A)*(Hcurstar + sigmacaliber*(dHcurstar + (S_M-S_A)))/((C_A+C_M)*(Hcurstar + sigmacaliber*dHcurstar));
    lim.Y0t = 0.5*rhoDs0*(MsSmooth - AfSmooth) - a3;
    lim.sigma_limit = sma_dissipation_limit_stress(lim.Y0t, lim.D, Hmin, Hmax, k1, sigmacrit);
    return lim;
}

void sma_check_dissipation(const std::string &where, const arma::vec &sigma, const arma::vec &ETMean,
                           const arma::vec &Ds, const double &Y0t, const double &D, const double &Hmin,
                           const double &Hmax, const double &k1, const double &sigmacrit) {
    const double sig_eq = Mises_stress(sigma);
    const double YtF = Y0t + D*sma_Hcur(sig_eq, Hmin, Hmax, k1, sigmacrit)*sig_eq;
    const double YtR = Y0t + D*arma::dot(sigma, ETMean);
    const bool forward = (Ds(0) > simcoon::iota) && (YtF <= 0.);
    const bool reverse = (Ds(1) > simcoon::iota) && (YtR <= 0.);
    if (!forward && !reverse) return;
    std::ostringstream msg;
    msg << where << ": negative dissipation of the " << (forward ? "forward" : "reverse")
        << " transformation (threshold Yt = " << (forward ? YtF : YtR) << " at a Mises stress of " << sig_eq
        << "). C_M < C_A: the forward and reverse transformation lines cross at high stress; the law is "
           "admissible below a Mises stress of " << sma_dissipation_limit_stress(Y0t, D, Hmin, Hmax, k1, sigmacrit)
        << " only. Lower the load or use C_M >= C_A.";
    throw exception_inadmissible_trial(msg.str());
}

} // namespace simcoon
