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

///@file Prony_Nfast.cpp
///@brief User subroutine for Prony series viscoelastic model in 3D case
///@author Chemisky, Chatzigeorgiou
///@version 1.0

#include <iostream>
#include <fstream>
#include <armadillo>
#include <simcoon/parameter.hpp>
#include <simcoon/Simulation/Maths/rotation.hpp>
#include <simcoon/Continuum_mechanics/Functions/constitutive.hpp>
#include <simcoon/Continuum_mechanics/Functions/contimech.hpp>
#include <simcoon/Continuum_mechanics/Umat/Mechanical/Viscoelasticity/linear_viscoelastic.hpp>
#include <simcoon/Continuum_mechanics/Umat/tangent_assembly.hpp>
#include <simcoon/Simulation/Maths/small_dense.hpp>
using namespace std;
using namespace arma;

namespace simcoon {
    
void umat_prony_Nfast_T(const vec &Etot, const vec &DEtot, vec &sigma, double &r, mat &dSdE, vec &dSdT, vec &drdE, double &drdT, const mat &DR, const int &nprops, const vec &props, const int &nstatev, vec &statev, const double &T, const double &DT,const double &Time,const double &DTime, double &Wm, double &Wm_r, double &Wm_ir, double &Wm_d, double &Wt, double &Wt_r, double &Wt_ir, const int &ndi, const int &nshr, const bool &start, double &tnew_dt, const int &tangent_mode)
{
    
    UNUSED(nprops);
    UNUSED(nstatev);
    UNUSED(Time);
    UNUSED(tnew_dt);
    
    //From the props to the material properties
    double rho = props(0);
    double c_p = props(1);
    double E0 = props(2);
    double nu0 = props(3);
    double alpha_iso = props(4);
    int N_prony = int(props(5));
    
    vec E_visco = zeros(N_prony);
    vec nu_visco = zeros(N_prony);
    vec etaB_visco = zeros(N_prony);
    vec etaS_visco = zeros(N_prony);
    
    for (int i=0; i<N_prony; i++) {
        E_visco(i) = props(6+i*4);
        nu_visco(i) = props(6+i*4+1);
        etaB_visco(i) = props(6+i*4+2);
        etaS_visco(i) = props(6+i*4+3);
    }
    
    //definition of the CTE tensor
    vec alpha = alpha_iso*Ith();
    
    //Define the viscoelastic stiffness
    mat L0 = L_iso(E0, nu0, "Enu");
    mat M0 = M_iso(E0, nu0, "Enu");
    ///@brief Temperature initialization
    double T_init = statev(0);
    
    //From the statev to the internal variables
    vec EV_tilde = zeros(6);
    
    std::vector<vec> EV_i(N_prony);
    vec v = zeros(N_prony);
    
    for (int i=0; i<N_prony; i++) {
        v(i) = statev(i*7+7);
        EV_i[i] = zeros(6);
        EV_i[i](0) = statev(i*7+7+1);
        EV_i[i](1) = statev(i*7+7+2);
        EV_i[i](2) = statev(i*7+7+3);
        EV_i[i](3) = statev(i*7+7+4);
        EV_i[i](4) = statev(i*7+7+5);
        EV_i[i](5) = statev(i*7+7+6);
    }
    
    //Rotation of internal variables (tensors)
    for (int i=0; i<N_prony; i++) {
        EV_i[i] = rotate_strain(EV_i[i], DR);
    }
    
    vec sigma_start = sigma;
    std::vector<vec> DEV_i(N_prony);
    std::vector<vec> A_v(N_prony);
    std::vector<vec> A_v_start(N_prony);

    std::vector<mat> L_i(N_prony);
    std::vector<mat> H_i(N_prony);
    
    for (int i=0; i<N_prony; i++) {
        L_i[i] = L_iso(E_visco(i), nu_visco(i), "Enu");
        H_i[i] = H_iso(etaB_visco(i), etaS_visco(i));
    }
    
    
    if(start) { //Initialization
        T_init = T;
        for (int i=0; i<N_prony; i++) {
            EV_i[i] = zeros(6);
        }
        sigma = zeros(6);
        sigma_start = zeros(6);
        
        Wm = 0.;
        Wm_r = 0.;
        Wm_ir = 0.;
        Wm_d = 0.;
        
        Wt = 0.;
        Wt_r = 0.;
        Wt_ir = 0.;
        
    }
    
    //Additional parameters and variables
    double c_0 = rho*c_p;
    
    //Variables at the start of the increment
    const std::vector<vec> EV_i_start = EV_i;
    // start strain from the start state, not Etot: condensed callers do not know every component
    vec sigma_EV = sigma_start;
    for (int i=0; i<N_prony; i++) sigma_EV += L_i[i]*EV_i_start[i];
    const vec eps_e_start = M0*sigma_EV;   // sigma = L0 (eps_e - EV_tilde), EV_tilde = M0 sum L_i EV_i
    for (int i=0; i<N_prony; i++) {
        A_v_start[i] = L_i[i]*(eps_e_start - EV_i[i]);
    }

    const vec eps_e = Etot + DEtot - alpha*(T + DT - T_init);
    const LinearViscoStep st = maxwell_parallel_step(L0, L_i, H_i, EV_i_start, eps_e, alpha, DTime);
    EV_tilde = zeros(6);
    for (int i=0; i<N_prony; i++) {
        EV_i[i] = st.EV_i[i];
        DEV_i[i] = EV_i[i] - EV_i_start[i];
        v(i) += norm_strain(DEV_i[i]);
        EV_tilde += (M0*L_i[i])*EV_i[i];
    }
    sigma = el_pred(L0, eps_e - EV_tilde);
    if (tangent_mode == tangent_none) {
        dSdE = L0;
        dSdT = -L0*alpha;
    }
    else {
        dSdE = st.dSdE;
        dSdT = st.dSdT;
    }

    //computation of the internal energy production
    double eta_r = c_0*log((T+DT)/T_init) + sum(alpha%sigma);
    double eta_r_start = c_0*log(T/T_init) + sum(alpha%sigma_start);
    
    double eta_ir = 0.;
    double eta_ir_start = 0.;
    
    double eta = eta_r + eta_ir;
    double eta_start = eta_r_start + eta_ir_start;
    
    double Deta = eta - eta_start;
    double Deta_r = eta_r - eta_r_start;
    double Deta_ir = eta_ir - eta_ir_start;

    // branch forces L_i (E - alpha dT - EV_i): dA_i/dE = L_i (I - dEV_i/dE),
    // dA_i/dT = -L_i (alpha + dEV_i/dT)
    double Dgamma_loc = 0.;
    vec dDgamma_dE = zeros(6);
    double dDgamma_dT = 0.;
    for (int i=0; i<N_prony; i++) {
        A_v[i] = L_i[i]*(eps_e - EV_i[i]);
        const vec A_mid2 = A_v_start[i] + A_v[i];
        const mat &dEVdE = st.dEVdE_i[i];
        const vec &dEVdT = st.dEVdT_i[i];
        Dgamma_loc += 0.5*sum(A_mid2%DEV_i[i]);
        dDgamma_dE += 0.5*(mul6_At(mul66(L_i[i], eye(6,6) - dEVdE), DEV_i[i]) + mul6_At(dEVdE, A_mid2));
        dDgamma_dT += 0.5*(-sum((L_i[i]*(alpha + dEVdT))%DEV_i[i]) + sum(dEVdT%A_mid2));
    }

    // heat of the increment and its derivatives (heat_source_increment)
    const double T1 = T + DT;
    heat_source_increment(Dgamma_loc, dDgamma_dE, dDgamma_dT, Deta, mul6_At(st.dSdE, alpha),
                          c_0/T1 + dot(alpha, st.dSdT), T, T1, r, drdE, drdT);
    
    //Computation of the mechanical and thermal work quantities
    Wm += 0.5*sum((sigma_start+sigma)%DEtot);
    Wm_r += 0.5*sum((sigma_start+sigma)%DEtot) - Dgamma_loc;
    Wm_ir += 0.;
    Wm_d += Dgamma_loc;
    
    const double T_lm = log_mean_temperature(T, T + DT);
    Wt += T_lm*Deta;
    Wt_r += T_lm*Deta_r;
    Wt_ir += T_lm*Deta_ir;
    
    statev(0) = T_init;
    //From the statev to the internal variables
    statev(1) = EV_tilde(0);
    statev(2) = EV_tilde(1);
    statev(3) = EV_tilde(2);
    statev(4) = EV_tilde(3);
    statev(5) = EV_tilde(4);
    statev(6) = EV_tilde(5);
    
    for (int i=0; i<N_prony; i++) {
        statev(i*7+7) = v(i);
        statev(i*7+7+1) = EV_i[i](0);
        statev(i*7+7+2) = EV_i[i](1);
        statev(i*7+7+3) = EV_i[i](2);
        statev(i*7+7+4) = EV_i[i](3);
        statev(i*7+7+5) = EV_i[i](4);
        statev(i*7+7+6) = EV_i[i](5);
    }
}

} //namespace smart

