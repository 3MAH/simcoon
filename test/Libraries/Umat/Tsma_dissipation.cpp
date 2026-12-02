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

///@file Tsma_dissipation.cpp
///@brief Admissible stress range of the unified SMA laws when C_M < C_A: the diagnostic read from
///       the props agrees with the kernels, and a transformation active beyond the limit stops the
///       computation.

#include <gtest/gtest.h>
#include <armadillo>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include <simcoon/parameter.hpp>
#include <simcoon/Continuum_mechanics/Functions/contimech.hpp>
#include <simcoon/Continuum_mechanics/Functions/sma.hpp>
#include <simcoon/Continuum_mechanics/Umat/Mechanical/SMA/unified_T.hpp>
#include <simcoon/Continuum_mechanics/Umat/Mechanical/SMA/unified_TR.hpp>
#include <simcoon/Continuum_mechanics/Umat/Thermomechanical/SMA/unified_T.hpp>
#include <simcoon/Continuum_mechanics/Umat/Thermomechanical/SMA/unified_TR.hpp>

using namespace std;
using namespace arma;
using namespace simcoon;

namespace {

// Common block of the unified SMA props, from the thermal expansions to the transformation penalties.
vec common_props(const double &C_A, const double &C_M) {
    return {1.e-6, 1.e-6, 0., 0.05, 0.021, 0., C_A, C_M, 220.65, 200.65, 240.65, 260.65,
            0.3, 0.3, 0.3, 0.3, 400., 0., 2., 1.e-6, 1.e-3, 1., 1.e8};
}

const vec reorientation = {100., 1500., 0.10, 1.e-6, 1.e-3, 1., 1.e8};
const vec thermal = {1.e-9, 500., 500.};   // rho, c_pA, c_pM

vec props_of(const string &name, const double &C_A, const double &C_M, const bool &thermomechanical) {
    const bool cubic = (name[4] == 'C');
    vec p = {0., 70000., 70000., 0.3, 0.3};
    if (cubic) p = join_cols(p, vec({26923., 26923.}));
    p = join_cols(p, common_props(C_A, C_M));
    if (name[3] == 'A') p = join_cols(p, vec({0.5, 0.5, 0.5, 1.5, 1.5, 1.5, 0.}));
    if (name[2] == 'R') p = join_cols(p, reorientation);
    if (thermomechanical) p = join_cols(thermal, p);
    return p;
}

// One strain increment of a kernel from the virgin state; returns the statev of the law.
vec first_increment(const string &name, const vec &props, const bool &thermomechanical, const double &T,
                    const vec &DEtot, vec &sigma) {
    const int nstatev = (name[2] == 'R') ? 30 : 17;
    vec statev = zeros(nstatev);
    const vec Etot = zeros(6);
    const mat DR = eye(3, 3);
    mat Lt = zeros(6, 6), L = zeros(6, 6);
    double Wm = 0., Wm_r = 0., Wm_ir = 0., Wm_d = 0., tnew_dt = 1.;
    sigma = zeros(6);
    if (!thermomechanical) {
        if (name[2] == 'R') umat_sma_unified_TR(name, Etot, DEtot, sigma, Lt, L, DR, props.n_elem, props, nstatev, statev, T, 0., 0., 1., Wm, Wm_r, Wm_ir, Wm_d, 3, 3, true, tnew_dt);
        else                umat_sma_unified_T(name, Etot, DEtot, sigma, Lt, L, DR, props.n_elem, props, nstatev, statev, T, 0., 0., 1., Wm, Wm_r, Wm_ir, Wm_d, 3, 3, true, tnew_dt);
    }
    else {
        double r = 0., drdT = 0., Wt = 0., Wt_r = 0., Wt_ir = 0.;
        vec dSdT = zeros(6), drdE = zeros(6);
        if (name[2] == 'R') umat_sma_unified_TR_T(name, Etot, DEtot, sigma, r, Lt, dSdT, drdE, drdT, DR, props.n_elem, props, nstatev, statev, T, 0., 0., 1., Wm, Wm_r, Wm_ir, Wm_d, Wt, Wt_r, Wt_ir, 3, 3, true, tnew_dt);
        else                umat_sma_unified_T_T(name, Etot, DEtot, sigma, r, Lt, dSdT, drdE, drdT, DR, props.n_elem, props, nstatev, statev, T, 0., 0., 1., Wm, Wm_r, Wm_ir, Wm_d, Wt, Wt_r, Wt_ir, 3, 3, true, tnew_dt);
    }
    return statev;
}

const char *const names[] = {"SMADI", "SMADC", "SMAAI", "SMAAC", "SMRDI", "SMRDC", "SMRAI", "SMRAC"};

} // namespace

TEST(Tsma_dissipation, limit_stress_is_the_root_of_the_threshold)
{
    const double Y0t = 5.6, D = -0.09, Hmin = 0.01, Hmax = 0.05, k1 = 0.02, sigmacrit = 50.;
    const double s = sma_dissipation_limit_stress(Y0t, D, Hmin, Hmax, k1, sigmacrit);
    const double Hcur = Hmin + (Hmax - Hmin)*(1. - exp(-k1*(s - sigmacrit)));
    EXPECT_NEAR(Y0t + D*Hcur*s, 0., 1.E-9);
    EXPECT_GE(s, -Y0t/(D*Hmax));

    EXPECT_TRUE(std::isinf(sma_dissipation_limit_stress(Y0t, 0., Hmin, Hmax, k1, sigmacrit)));
    EXPECT_TRUE(std::isinf(sma_dissipation_limit_stress(Y0t, 0.09, Hmin, Hmax, k1, sigmacrit)));
    EXPECT_TRUE(std::isinf(sma_dissipation_limit_stress(Y0t, D, 0., 0., k1, sigmacrit)));
    EXPECT_EQ(sma_dissipation_limit_stress(-1., D, Hmin, Hmax, k1, sigmacrit), 0.);
}

TEST(Tsma_dissipation, diagnostic_agrees_with_the_kernels)
{
    const vec DEtot = {1.E-5, 0., 0., 0., 0., 0.};
    for (const bool thermomechanical : {false, true}) {
        for (const char *name : names) {
            const vec props = props_of(name, 6., 5., thermomechanical);
            vec sigma;
            const vec statev = first_increment(name, props, thermomechanical, 290., DEtot, sigma);
            const SMADissipationLimit lim = sma_dissipation_limit(name, props, thermomechanical);
            EXPECT_EQ(lim.D, statev(12)) << name << " thermomechanical=" << thermomechanical;
            EXPECT_EQ(lim.Y0t, statev(16)) << name << " thermomechanical=" << thermomechanical;
            EXPECT_LT(lim.D, 0.);
            EXPECT_TRUE(std::isfinite(lim.sigma_limit));
        }
    }
    EXPECT_TRUE(std::isinf(sma_dissipation_limit("SMADI", props_of("SMADI", 5., 6., false)).sigma_limit));
    EXPECT_THROW(sma_dissipation_limit("EPICP", props_of("SMADI", 6., 5., false)), std::invalid_argument);
    EXPECT_THROW(sma_dissipation_limit("SMADI", vec(10, fill::zeros)), std::invalid_argument);
}

// T far above A_f: the forward transformation starts beyond the limit stress.
TEST(Tsma_dissipation, transformation_beyond_the_limit_stops_the_computation)
{
    const vec DEtot = {0.03, -0.009, -0.009, 0., 0., 0.};
    for (const bool thermomechanical : {false, true}) {
        for (const char *name : names) {
            vec sigma;
            EXPECT_THROW(first_increment(name, props_of(name, 10., 4., thermomechanical), thermomechanical, 400., DEtot, sigma),
                         std::runtime_error) << name << " thermomechanical=" << thermomechanical;
            // C_M >= C_A: same path, no limit
            EXPECT_NO_THROW(first_increment(name, props_of(name, 4., 10., thermomechanical), thermomechanical, 400., DEtot, sigma))
                << name << " thermomechanical=" << thermomechanical;
        }
    }
}

// Below the limit the law with C_M < C_A transforms and runs as before.
TEST(Tsma_dissipation, transformation_below_the_limit_runs)
{
    const vec DEtot = {0.008, -0.0024, -0.0024, 0., 0., 0.};
    for (const char *name : names) {
        const vec props = props_of(name, 6., 5., false);
        vec sigma;
        vec statev;
        ASSERT_NO_THROW(statev = first_increment(name, props, false, 290., DEtot, sigma)) << name;
        EXPECT_GT(statev(1), 1.E-3) << name;
        EXPECT_LT(Mises_stress(sigma), sma_dissipation_limit(name, props).sigma_limit) << name;
    }
}
