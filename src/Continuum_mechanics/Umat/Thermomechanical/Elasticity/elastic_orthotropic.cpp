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

///@file elastic_orthotropic.cpp
///@brief User subroutine for ortothropic elastic materials in 3D case

#include <iostream>
#include <fstream>
#include <armadillo>
#include <simcoon/parameter.hpp>
#include <simcoon/Continuum_mechanics/Functions/constitutive.hpp>
#include <simcoon/Continuum_mechanics/Umat/Thermomechanical/Elasticity/elastic_orthotropic.hpp>
#include <simcoon/Continuum_mechanics/Umat/tangent_assembly.hpp>

using namespace std;
using namespace arma;

namespace simcoon{

void umat_elasticity_ortho_T(const vec &Etot, const vec &DEtot, vec &sigma, double &r, mat &dSdE, vec &dSdT, vec &drdE, double &drdT, const mat &DR, const int &nprops, const vec &props, const int &nstatev, vec &statev, const double &T, const double &DT,const double &Time,const double &DTime, double &Wm, double &Wm_r, double &Wm_ir, double &Wm_d, double &Wt, double &Wt_r, double &Wt_ir, const int &ndi, const int &nshr, const bool &start, double &tnew_dt, const int &tangent_mode)
{  	

    UNUSED(Etot);
    UNUSED(DR);
    UNUSED(nprops);
    UNUSED(nstatev);
    UNUSED(statev);
    UNUSED(T);
    UNUSED(Time);
    UNUSED(tnew_dt);
    
	//From the props to the material properties
    double rho = props(0);
    double c_p = props(1);
    double Ex = props(2);
	double Ey = props(3);
	double Ez = props(4);
	double nuxy = props(5);
	double nuxz = props(6);
    double nuyz = props(7);
	double Gxy = props(8);
	double Gxz = props(9);
    double Gyz = props(10);
	double alphax = props(11);
	double alphay = props(12);
    double alphaz = props(13);
    
    double T_init = statev(0);
    
    //definition of the CTE tensor
    vec alpha = zeros(6);
    alpha(0) = alphax;
    alpha(1) = alphay;
    alpha(2) = alphaz;    
    
    //Elastic stiffness tensor and thermal tensor
    dSdE = L_ortho(Ex,Ey,Ez,nuxy,nuxz,nuyz,Gxy,Gxz,Gyz, "EnuG");
    dSdT = -1.*dSdE*alpha;
    
    if(start) { //Initialization
        T_init = T;
        sigma = zeros(6);
        
        Wm = 0.;
        Wm_r = 0.;
        Wm_ir = 0.;
        Wm_d = 0.;
        
        Wt = 0.;
        Wt_r = 0.;
        Wt_ir = 0.;        
    }
    
    //Additional parameters
    double c_0 = rho*c_p;
    
    vec sigma_start = sigma;
    
    //Compute the elastic strain and the related stress
    vec Eel = Etot + DEtot - alpha*(T+DT-T_init);
    sigma = el_pred(dSdE, Eel);
    
    //Computation of the increments of variables
    vec Dsigma = sigma - sigma_start;
    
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
    
    // heat of the increment (no dissipation) and its derivatives (heat_source_increment)
    const double T1 = T + DT;
    heat_source_increment(0., zeros(6), 0., Deta, dSdE.t()*alpha, c_0/T1 + sum(dSdT%alpha), T, T1, r, drdE, drdT);
    
    double Dgamma_loc = 0.;
    
    //Computation of the mechanical and thermal work quantities
    Wm += 0.5*sum((sigma_start+sigma)%DEtot);
    Wm_r += 0.5*sum((sigma_start+sigma)%(DEtot));
    Wm_ir += 0.;
    Wm_d += Dgamma_loc;
    
    const double T_lm = log_mean_temperature(T, T + DT);
    Wt += T_lm*Deta;
    Wt_r += T_lm*Deta_r;
    Wt_ir += T_lm*Deta_ir;
    
    statev(0) = T_init;
}

} //namespace simcoon
