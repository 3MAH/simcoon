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
* @file umat_smart.hpp
* @author Yves Chemisky 
* @brief Implemented in 1D-2D-3D
* @section Selection of constitutive laws and transfer to between Abaqus and simcoon formats
*/

#pragma once
#include <cmath>
#include <map>
#include <string>
#include <vector>
#include <armadillo>
#include <simcoon/Simulation/Phase/phase_characteristics.hpp>
#include <simcoon/Continuum_mechanics/Umat/fea_transfer.hpp>
#include <simcoon/Continuum_mechanics/Umat/umat_registry.hpp>

extern "C"{
/**
 * @brief run a Abaqus umat_ using standard Abaqus UMAT arguments
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param sse unused
 * @param spd unused
 * @param scd unused
 * @param rpl unused
 * @param ddsddt array containing the thermal tangent operator
 * @param drplde unused
 * @param drpldt unused
 * @param stran array containing total strain component (dimension ntens) at the beginning of increment
 * @param dstran array containing the component of total strain increment (dimension ntens)
 * @param time two compoenent array : first component is the value of step time at the beginning of the current increment and second component is the value of total time at the beginning of the current increment
 * @param dtime time increment
 * @param temperature temperature value at the beginning of increment
 * @param Dtemperature temperature increment
 * @param predef unused
 * @param dpred unused
 * @param cmname user-defined material name
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param ntens number stress and strain components
 * @param nstatev number of evolution variables
 * @param props array containing material properties
 * @param nprops number of material properties
 * @param coords coordinates of the considered point
 * @param drot rotation increment matrix (dimension 3*3)
 * @param pnewdt ratio of suggested new time increment
 * @param celent characteristic element length
 * @param dfgrd0 array containing the deformation gradient at the beginning of increment (dimension 3*3)
 * @param dfgrd1 array containing the deformation gradient at the end of increment (dimension 3*3)
 * @param noel element number
 * @param npt integration point number
 * @param layer layer number - not used
 * @param kspt section point number within the current layer - not used
 * @param kstep step number
 * @param kinc increment number
 * @details Example: 
 * @code         
        ///Macroscopic state variables and control increments
        double stress[6];
        double stran[6];
        double dstran[6];
        double temperature;
        double Dtemperature;
        
        // Umat variable list unused here
        double sse = 0.;
        double spd = 0.;
        double scd = 0.;
        double rpl = 0.;
        double drpldt = 0.;
        double predef = 0.;
        double dpred = 0.;
        int layer = 0;
        int kspt = 0;
        double celent = 0.;
        double dfgrd0[9];
        double dfgrd1[3];
        double drplde[6];
        double coords = 0;
        double drot[9];
            
        // Usefull UMAT variables
        int ntens = 6;
        int noel = 1;
        int npt = 1;
        int kstep = 0;
        int kinc = 0;
        double ddsdde[36];
        double ddsddt[6];
        char cmname[80];   // CMNAME as Abaqus passes it: space padded, no terminator
        int nprops = 2
        double props[nprops];
        int nstatev = 1
        double statev[nstatev];
        double pnewdt = 1.
        double time[2];
        double dtime;
        
        umat_(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, stran, dstran, time, dtime, temperature, Dtemperature, predef, dpred, cmname, ndi, nshr, ntens, nstatev, props, nprops, coords, drot, pnewdt, celent, dfgrd0, dfgrd1, noel, npt, layer, kspt, kstep, kinc);        
    }
 * @endcode
*/
	void umat_(double *stress, double *statev, double *ddsdde, double &sse, double &spd, double &scd, double &rpl, double *ddsddt, double *drplde, double &drpldt, const double *stran, const double *dstran, const double *time, const double &dtime, const double &temperature, const double &Dtemperature, const double &predef, const double &dpred, char *cmname, const int &ndi, const int &nshr, const int &ntens, const int &nstatev, const double *props, const int &nprops, const double &coords, const double *drot, double &pnewdt, const double &celent, const double *dfgrd0, const double *dfgrd1, const int &noel, const int &npt, const double &layer, const int &kspt, const int &kstep, const int &kinc);
}

namespace simcoon{

/** @addtogroup umat_mechanical
 *  @{
 */


/**
 * @brief Set the size of the statev vector, required to store information of an phase_characteristics object
 * @param rve Reference to the phase characteristics object.
 * @param size Reference to the size of the statev vector
 * @details Example: 
 * @code 
    phase_characteristics rve;
    rve.sptr_matprops->update(0, umat_name, 1, psi_rve, theta_rve, phi_rve, props.n_elem, props);
    rve.construct(0,1);
    rve.sptr_sv_global->update(zeros(6), zeros(6), zeros(6), zeros(6), zeros(6), zeros(6), zeros(6), zeros(6), zeros(6), zeros(6), zeros(3,3), zeros(3,3), eye(3,3), eye(3,3), T_init, 0., nstatev, zeros(nstatev), zeros(nstatev));
    unsigned int statev_abaqus = 0;
    size_statev(rve, statev_abaqus);
    cout << "The Umat has a number of statev equal to: " << statev_abaqus << endl;	
 * @endcode
*/
void size_statev(phase_characteristics &rve, unsigned int &size);
    
/**
 * @brief From mechanical variables stored in a statev vector, parse a rve object that contains all information about the phases. 
 *
 * Layout, per sub-phase and recursively (depth first), \f$ 57 + n_{statev} \f$ slots from @p pos:
 * | Slots | Content |
 * |-------|---------|
 * | 0-5 | Etot |
 * | 6-11 | DEtot |
 * | 12-17 | sigma |
 * | 18 | unused |
 * | 19 | T |
 * | 20 | DT |
 * | 21-56 | Lt (6x6, column by column) |
 * | 57 ... | the statev of the phase, then its own sub-phases |
 * phases_2_statev writes the same layout; size_statev counts it.
 * @param rve Reference to the phase characteristics object.
 * @param pos Reference to the position in the statev vector that contain subphase information
 * @param statev Reference to the statev vector that hold the information.
 * @details Example: 
 * @code 
    unsigned int nstatev_multi = nstatev-nstatev_macro-4;
    vec statev_macro = zeros(nstatev_macro);
    vec statev_multi(&statev[nstatev_macro+4], nstatev_multi, false, false);
    
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_macro);
    rve.sptr_matprops->resize(nprops_macro);
    unsigned int pos=0;    
    statev_2_phases(rve, pos, statev_multi);
 * @endcode
*/
void statev_2_phases(phase_characteristics &rve, unsigned int &pos, const arma::vec &statev);

/**
 * @brief From a rve object, write a statev vector that contains all information about the phases
 * @param statev Reference to the statev vector that hold the information.
 * @param pos Reference to the position in the statev vector that contain subphase information
 * @param rve Reference to the phase characteristics.
 * @details Example: 
 * @code 
    unsigned int nstatev_multi = nstatev-nstatev_macro-4;
    vec statev_macro = zeros(nstatev_macro);
    vec statev_multi(&statev[nstatev_macro+4], nstatev_multi, false, false);
    
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_macro);
    rve.sptr_matprops->resize(nprops_macro);
    
    unsigned int pos=0;
    
    statev_2_phases(rve, pos, statev_multi);
	abaqus2smart_M(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev_macro, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, props_macro, rve_sv_M->Wm, rve_sv_M->statev, DR, start);
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops_macro, props_macro);
    start = true;
    select_umat_M(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);
    phases_2_statev(statev_multi, pos, rve);
 * @endcode
*/
void phases_2_statev(arma::vec &statev, unsigned int &pos, const phase_characteristics &rve);

/**
 * @brief From a abaqus umat_ function, get the essential simcoon variables for a mechanical simulation 
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param nstatev number of evolution variables
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param sigma arma::vec containing the components of the stress tensor
 * @param Lt arma::mat containing the mechanical tangent operator
 * @param Wm variables related to mechanical work
 * @param statev_smart evolution variables in the form of an arma::vec
 * @details Example: 
 * @code 
        // Macroscopic state variables and control increments
        double stress[6];
        double stran[6];
        double dstran[6];
        double temperature;
        double Dtemperature;
        
        // Umat variable list unused here
        double sse = 0.;
        double spd = 0.;
        double scd = 0.;
        double rpl = 0.;
        double drpldt = 0.;
        double predef = 0.;
        double dpred = 0.;
        int layer = 0;
        int kspt = 0;
        double celent = 0.;
        double dfgrd0[9];
        double dfgrd1[3];
        double drplde[6];
        double coords = 0;
        double drot[9];
            
        // Usefull UMAT variables
        int ntens = 6;
        int noel = 1;
        int npt = 1;
        int kstep = 0;
        int kinc = 0;
        double ddsdde[36];
        double ddsddt[6];
        char cmname[80];   // CMNAME as Abaqus passes it: space padded, no terminator
        std::memset(cmname, ' ', sizeof(cmname));
        std::memcpy(cmname, rve.sptr_matprops->umat_name.data(), std::min<std::size_t>(rve.sptr_matprops->umat_name.size(), sizeof(cmname)));
        int nprops = rve.sptr_matprops->nprops;
        double props[nprops];
        int nstatev = rve.sptr_sv_global->nstatev;
        double statev[nstatev+4];                   //+4 for a mechanical response to store Wm components
        double pnewdt = tnew_dt;
        double time[2];
        double dtime;
        
        auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_local);
        
        smart2abaqus_M_full(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, rve.sptr_matprops->props, rve_sv_M->Wm, rve_sv_M->statev, DR, start);
//        smart2abaqus_M(stress, ddsdde, statev, ndi, nshr, rve_sv_M->sigma, rve_sv_M->statev, rve_sv_M->Wm, rve_sv_M->Lt);
        umat_(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, stran, dstran, time, dtime, temperature, Dtemperature, predef, dpred, cmname, ndi, nshr, ntens, nstatev, props, nprops, coords, drot, pnewdt, celent, dfgrd0, dfgrd1, noel, npt, layer, kspt, kstep, kinc);
        
        abaqus2smart_M_light(stress, ddsdde, nstatev, statev, ndi, nshr, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Wm, rve_sv_M->statev);
 * @endcode
*/
void abaqus2smart_M_light(const double *stress, const double *ddsdde, const int &nstatev, double *statev, const int &ndi, const int &nshr, arma::vec &sigma, arma::mat &Lt, arma::vec &Wm, arma::vec &statev_smart);
    
/**
 * @brief From a abaqus umat_ function, get the simcoon variables for a mechanical simulation 
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param stran array containing total strain component (dimension ntens) at the beginning of increment
 * @param dstran array containing the component of total strain increment (dimension ntens)
 * @param time two compoenent array : first component is the value of step time at the beginning of the current increment and second component is the value of total time at the beginning of the current increment
 * @param dtime time increment
 * @param temperature temperature value at the beginning of increment
 * @param Dtemperature temperature increment
 * @param nstatev number of evolution variables
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param nprops number of material properties
 * @param props array containing material properties
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param drot rotation increment matrix (dimension 3*3)
 * @param sigma arma::vec containing the components of the stress tensor
 * @param Lt arma::mat containing the mechanical tangent operator
 * @param Etot arma::vec containing total strain component at the beginning of increment
 * @param DEtot arma::vec containing the component of total strain increment
 * @param T temperature value at the beginning of increment
 * @param DT temperature increment
 * @param Time value of step time at the beginning of the current increment 
 * @param DTime Increment of time
 * @param props_smart arma::vec containing material properties
 * @param Wm variables related to mechanical work
 * @param statev_smart evolution variables in the form of an arma::vec
 * @param DR arma::mat increment of rigid body rotation
 * @param start bolean that states if it is the beginning of the simulation (or not)
 * @details Example: 
 * @code 
	bool start = false;
	double Time = 0.;
	double DTime = 0.;
    int solver_type = 0;
    
	int nstatev_smart = nstatev - 4 - make_condensed_state(ndi, nshr).C.n_elem;   // Wm, free strain (ndi < 3), law
    vec props_smart = zeros(nprops);
    vec statev_smart = zeros(nstatev_smart);
    
	vec sigma = zeros(6);
	vec Etot = zeros(6);
	vec DEtot = zeros(6);
	mat Lt = zeros(6,6);
	mat DR = zeros(3,3);
    vec Wm = zeros(4);
    
	string umat_name(cmname);
	umat_name = umat_name.substr(0, 5);
	   
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_smart);
    rve.sptr_matprops->resize(nprops);
    
	abaqus2smart_M(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, props_smart, rve_sv_M->Wm, rve_sv_M->statev, DR, start);
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops, props_smart);
    select_umat_M(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);
 * @endcode
*/
void abaqus2smart_M(const double *stress, const double *ddsdde, const double *stran, const double *dstran, const double *time, const double &dtime, const double &temperature, const double &Dtemperature, const int &nprops,const double *props, const int &nstatev, double *statev, const int &ndi, const int &nshr, const double *drot, arma::vec &sigma, arma::mat &Lt, arma::vec &Etot, arma::vec &DEtot, double &T, double &DT, double &Time, double &DTime, arma::vec &props_smart, arma::vec &Wm, arma::vec &statev_smart, arma::mat &DR, bool &start);

/**
 * @brief From a abaqus umat_ function, get the simcoon variables for a thermo-mechanical simulation 
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param ddsddt array containing the mechanical/thermal tangent operator
 * @param drplde array containing the heat source/strain tangent operator
 * @param drpldt array containing the heat source/temperature tangent operator
 * @param stran array containing total strain component (dimension ntens) at the beginning of increment
 * @param dstran array containing the component of total strain increment (dimension ntens)
 * @param time two compoenent array : first component is the value of step time at the beginning of the current increment and second component is the value of total time at the beginning of the current increment
 * @param dtime time increment
 * @param temperature temperature value at the beginning of increment
 * @param Dtemperature temperature increment
 * @param nstatev number of evolution variables
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param nprops number of material properties
 * @param props array containing material properties
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param drot rotation increment matrix (dimension 3*3)
 * @param sigma arma::vec containing the components of the stress tensor
 * @param dSdE arma::mat containing the mechanical tangent operator
 * @param dSdT arma::vec, the stress-temperature derivative (6)
 * @param drpldE arma::vec, the heat source-strain derivative (6)
 * @param drpldT the heat source-temperature derivative
 * @param Etot arma::vec containing total strain component at the beginning of increment
 * @param DEtot arma::vec containing the component of total strain increment
 * @param T temperature value at the beginning of increment
 * @param DT temperature increment
 * @param Time value of step time at the beginning of the current increment 
 * @param DTime Increment of time
 * @param props_smart arma::vec containing material properties
 * @param Wm variables related to mechanical work
 * @param Wt variables related to thermal work
 * @param statev_smart evolution variables in the form of an arma::vec
 * @param DR arma::mat increment of rigid body rotation
 * @param start bolean that states if it is the beginning of the simulation (or not)
 * @details Example: 
 * @code 
	bool start = false;
	double Time = 0.;
	double DTime = 0.;
    int solver_type = 0;
    
	int nstatev_smart = nstatev-7;
    vec props_smart = zeros(nprops);
    vec statev_smart = zeros(nstatev_smart);
    
    vec sigma = zeros(6);
    vec Etot = zeros(6);
    vec DEtot = zeros(6);    
    mat dSdE = zeros(6,6);
    vec dSdT = zeros(6);
    vec drpldE = zeros(6);
    double drpldT = 0.;
    mat DR = zeros(3,3);
    vec Wm = zeros(4);
    vec Wt = zeros(3);
    double T = 0.;
    double DT = 0.;
    double r = 0.;
    
	abaqus2smart_T(stress, ddsdde, ddsddt, drplde, drpldt, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev, statev, ndi, nshr, drot, sigma, dSdE, dSdT, drpldE, drpldT, Etot, DEtot, T, DT, Time, DTime, props_smart, Wm, Wt, statev_smart, DR, start);
 * @endcode
*/
void abaqus2smart_T(const double *stress, const double *ddsdde, const double *ddsddt, const double *drplde, const double &drpldt, const double *stran, const double *dstran, const double *time, const double &dtime, const double &temperature, const double &Dtemperature, const int &nprops, const double *props, const int &nstatev, double *statev, const int &ndi, const int &nshr, const double *drot, arma::vec &sigma, arma::mat &dSdE, arma::vec &dSdT, arma::vec &drpldE, double &drpldT, arma::vec &Etot, arma::vec &DEtot, double &T, double &DT, double &Time, double &DTime, arma::vec &props_smart, arma::vec &Wm, arma::vec &Wt, arma::vec &statev_smart, arma::mat &DR, bool &start);

/**
 * @brief From the name of the umat, select the appropriate function to determine the thermo-mechanical response
 * @param rve Reference to the phase characteristics.
 * @param DR arma::mat increment of rigid body rotation
 * @param Time value of step time at the beginning of the current increment 
 * @param DTime Increment of time
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param start bolean that states if it is the beginning of the simulation (or not)
 * @param solver_type type of solver to be used (0 = Newton-Raphson)
 * @param tnew_dt New increment of time if the max number of iteration has not converged
 * @details With ndi < 3 the components outside the (ndi, nshr) state are stress-free: the law runs
 * 3D and their strain increment is solved around it (condensed_state.hpp), the global state being
 * restored before every evaluation; the stress and the tangent leave condensed on the kept
 * components (zero elsewhere), ready for smart2abaqus. No convergence: start state kept, tnew_dt < 1.
 * Example: 
 * @code 
    bool start = false;
    double Time = 0.;
    double DTime = 0.;
    int solver_type = 0;
    
    int nstatev_smart = nstatev - 7 - make_condensed_state(ndi, nshr).C.n_elem;   // Wm, Wt, free strain (ndi < 3), law
    vec props_smart = zeros(nprops);
    vec statev_smart = zeros(nstatev_smart);
    
    vec sigma = zeros(6);
    vec Etot = zeros(6);
    vec DEtot = zeros(6);
    mat dSdE = zeros(6,6);
    vec dSdT = zeros(6);
    vec drpldE = zeros(6);
    double drpldT = 0.;
    mat DR = zeros(3,3);
    vec Wm = zeros(4);
    vec Wt = zeros(3);
    
    string umat_name(cmname);
    umat_name = umat_name.substr(0, 5);
	   
    phase_characteristics rve;
    rve.construct(0,2);
    auto rve_sv_T = std::dynamic_pointer_cast<state_variables_T>(rve.sptr_sv_global);
    rve_sv_T->resize(nstatev_smart);
    rve.sptr_matprops->resize(nprops);

    
    abaqus2smart_T(stress, ddsdde, ddsddt, drplde, drpldt, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev, statev, ndi, nshr, drot, rve_sv_T->sigma, rve_sv_T->dSdE, rve_sv_T->dSdT, rve_sv_T->drdE, rve_sv_T->drdT, rve_sv_T->Etot, rve_sv_T->DEtot, rve_sv_T->T, rve_sv_T->DT, Time, DTime, props_smart, rve_sv_T->Wm, rve_sv_T->Wt, rve_sv_T->statev, DR, start);
    
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops, props_smart);
    select_umat_T(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);
 * @endcode
*/
void select_umat_T(phase_characteristics &rve, const arma::mat &DR_global,const double &Time,const double &DTime, const int &ndi, const int &nshr, bool &start, const int &solver_type, double &tnew_dt);

/**
 * @brief True for the external plugin names (UMEXT, UMABA, UMANS): laws loaded from a library at
 *        run time, served by the solver's small-strain route only.
 */
bool is_external_plugin(const std::string &umat_name);

/**
 * @brief The output conventions of a kernel on the finite-strain route (umat_entry::convention).
 *
 * @param umat_name the law name
 * @throw std::invalid_argument for a name the finite-strain route does not serve (unknown, or
 *        small-strain only): never a default, a missing stress measure is an error of exactly J
 */
umat_convention output_convention_of(const std::string &umat_name);

/**
 * @brief True when the named umat kernel's raw in/out stress is the KIRCHHOFF stress.
 *
 * Reads the registry as output_convention_of but never throws: a name off the finite-strain
 * route (unknown, or small-strain only) returns false, i.e. the stress is left alone. Used by
 * the python wrapper for every name it serves.
 */
bool stress_output_is_kirchhoff(const std::string &umat_name);

/**
 * @brief True when the named kernel can run under the total formulation (corate_type_total).
 *
 * Under the total formulation a law works on \f$ \ln\mathbf{U} \f$ and on its dual stress
 * \f$ \mathbf{T} \f$. Served: the log-strain boxes, whose output is then \f$ \mathbf{T} \f$, and
 * the hyperelastic kernels built on \f$ \mathbf{F} \f$, whose output stays the true
 * \f$ \boldsymbol{\tau} \f$. Refused: the rate law HYPOO, which integrates from a start stress
 * that has no meaning in that space, and any kernel whose stress is not the Kirchhoff stress.
 * MODUL is a log-strain box: it is told the form (KinematicForm) so that its hyperelastic block
 * returns the stress dual to its strain. Never throws.
 */
bool total_formulation_serves(const std::string &umat_name);

/**
 * @brief True when the named kernel can return its tangent as \f$ \partial\mathbf{S}/\partial\mathbf{E} \f$
 *        (umat_convention::material_tangent, corate_type_material_tangent): the kernels built on
 *        \f$ \mathbf{F} \f$ (hyperelastic potentials, Saint-Venant-Kirchhoff). Never throws.
 */
bool material_tangent_serves(const std::string &umat_name);

/**
 * @brief Minimal sizes of a law on one face, -1 for a size the library cannot tell.
 */
struct umat_sizes {
    int nprops = -1;    ///< minimal number of props
    int nstatev = -1;   ///< minimal number of statev
};

/**
 * @brief Minimal number of props and statev of a law (umat_registry, umat_size), on its mechanical
 *        or thermomechanical face.
 * @details A law with repeated items (the branches of PRONK and ZENNK, the terms of OGDEN and
 *          SWANH, the fibre families of HOLZA, the surfaces of EPHIN, EPCHG, the variants of SMAMO)
 *          and the names served by the modular engine (their statev, MODUL) need @p props: with
 *          too few values to count from, @c nprops is what reading the count takes and
 *          @c nstatev is -1; with none, both are -1. -1 also for the plugins, PYEXT and the
 *          mean-field schemes, whose sizes are not the library's.
 * @param umat_name the law
 * @param props its props (may be empty)
 * @param thermomechanical the thermomechanical face (props with the thermal values in front)
 * @throw std::invalid_argument for a name the library, or that face, does not serve
 */
umat_sizes umat_sizes_of(const std::string &umat_name, const arma::vec &props, const bool &thermomechanical = false);

/**
 * @brief Checks the number of props of a run against the law: every entry (solver, sim.umat,
 *        sim.umat_T) calls it before the first kernel call.
 * @param umat_name the law of the run
 * @param props its props, one column per material point
 * @param thermomechanical a thermomechanical run
 * @throw std::invalid_argument naming the law, the count needed and the count given
 */
void check_props_size(const std::string &umat_name, const arma::mat &props, const bool &thermomechanical);

/**
 * @brief Checks the complementarity option of a run (solver_params::ncp, the @c ncp of
 *        @c sim.umat) against the law it drives: the default (0) passes for every law, another
 *        function only for the kernels whose local Newton reads it (kernel_reads_ncp), under
 *        either integrator (the semi-smooth ones are refused further under the cutting plane by
 *        MODUL for an Armstrong-Frederick back stress and by the SMA kernels, sma_ncp_method).
 * @param umat_name the law of the run
 * @param ncp the NCPMethod code
 * @param thermomechanical a thermomechanical run
 * @throw std::invalid_argument for an unknown code (ncp_method_of), or a law that does not read it
 */
void check_ncp_serves(const std::string &umat_name, const int &ncp, const bool &thermomechanical);

/**
 * @brief Checks the closest-point integrator (kernel code tangent_closest_point) against the law it
 *        drives, so that it is never ignored silently and the code 3 never reaches a law that does
 *        not read it (a Python law, PYEXT, receives 0, 1 or 2 only).
 *
 * Accepted: the mechanical EPICP, EPCHA, MODUL and the names routed to its adapters (code 201),
 * the SMA kernels SMADI/SMADC/SMAAI/SMAAC and SMRDI/SMRDC/SMRAI/SMRAC, and EPJCK, whose radial
 * cutting plane is the closest-point projection by construction; the thermomechanical EPICP,
 * EPKCP and the SMA kernels. Every other code passes.
 * @param umat_name the law of the run
 * @param tangent_mode the kernel code (kernel_tangent_mode)
 * @param thermomechanical a thermomechanical run or block
 * @throw std::invalid_argument for the closest point on a law without one
 */
void check_integrator_serves(const std::string &umat_name, const int &tangent_mode, const bool &thermomechanical);

/**
 * @brief Whether an exception out of a kernel is a trial state outside the admissible range of the
 *        law (exception_inadmissible_trial), which a smaller increment may cure.
 * @details Tested inside the library: a module linking it cannot rely on a typed catch across
 *          the shared-library boundary.
 */
bool is_inadmissible_trial(const std::exception &e);

/**
 * @brief Warnings a law raises on its props before the first increment, without running it.
 *
 * The single entry of the start checks of every law: the solver and the point-wise Python entries
 * (sim.umat, sim.umat_T on a start call) call it and report the messages, so a host code needs no
 * knowledge of the law. Checks served:
 * - the unified SMA kernels (SMADI, SMADC, SMAAI, SMAAC, SMRDI, SMRDC, SMRAI, SMRAC): when
 *   \f$ C_M < C_A \f$ the transformation lines cross and the law is admissible below the Mises
 *   stress \f$ \sigma^* \f$ of sma_dissipation_limit() only.
 *
 * @param umat_name the law
 * @param props its props (starting with rho, c_p... on the thermomechanical face)
 * @param thermomechanical props of the thermomechanical kernel
 * @return one message per warning; empty for a law without start check, an unknown name or props
 *         the check cannot read (the kernel reports those)
 */
std::vector<std::string> umat_start_warnings(const std::string &umat_name, const arma::vec &props, const bool &thermomechanical = false);

/**
 * @brief The tangent code the kernels read for a choice of local integrator and tangent operator.
 *
 * The run chooses three things apart: the local integrator (@p integrator, integrator_* constants),
 * the complementarity function inside it (ncp) and the operator handed to the global Newton
 * (@p tangent_mode: none, continuum or algorithmic, the consistent operator of the integrator that
 * ran). The kernels read one code, the closest-point integrator standing as its own codes
 * (integrates_closest_point, tangent_choice_of in parameter.hpp):
 * - integrator_cutting_plane: @p tangent_mode none, continuum or algorithmic, as given;
 * - integrator_closest_point: tangent_closest_point (algorithmic: the exact operator of the
 *   closest-point map), tangent_closest_point_continuum (the continuum operator of the converged
 *   state) or tangent_closest_point_none (the elastic operator);
 * - integrator_default: the integrator of the law @p umat_name, closest point for the unified SMA
 *   laws (SMADI/SMADC/SMAAI/SMAAC, SMRDI/SMRDC/SMRAI/SMRAC), cutting plane for the others
 *   (kernel_defaults_closest_point). The single place where the default is resolved: the solver,
 *   the dispatch of a state (state_variables::integrator) and sim.umat / sim.umat_T go through it.
 * @p tangent_mode = tangent_closest_point is refused: the closest point is chosen by @p integrator.
 * Which laws accept the result is check_integrator_serves; inside one of them, a row without a
 * closest-point update (a Tresca or Drucker row of MODUL) keeps the cutting plane (see the UMAT
 * catalogue).
 * @param integrator integrator_cutting_plane, integrator_closest_point or integrator_default
 * @param tangent_mode tangent_none, tangent_continuum or tangent_algorithmic
 * @param umat_name the law, read under integrator_default only
 * @throw std::invalid_argument for an unknown code, a combination outside the above, or
 *        integrator_default without a law the library serves
 */
int kernel_tangent_mode(const int &integrator, const int &tangent_mode, const std::string &umat_name = "");

/**
 * @brief True when the named thermomechanical kernel can run under the total formulation.
 *
 * The thermomechanical kernels admitted are those written as log-strain boxes: Kirchhoff stress,
 * secant in the strain they are fed, so that the total form hands them \f$ \ln\mathbf{U} \f$ and
 * reads \f$ \mathbf{T} \f$, with \f$ \mathbf{T}:\dot{\mathbf{H}} = \boldsymbol{\tau}:\mathbf{D} \f$
 * carrying their free energy, dissipation and heat over exactly. The list is explicit: a new
 * kernel (one written on the Cauchy stress or on \f$ \mathbf{F} \f$) is refused under the total
 * form until it is checked and added. Never throws.
 */
bool total_formulation_serves_T(const std::string &umat_name);

/**
 * @brief Checks the thermal inputs of a start call of a thermomechanical law.
 *
 * Every thermomechanical law reads \f$ \rho \f$ and \f$ c_p \f$ (per mass, at constant stress) as its
 * first two props (the unified SMA laws: \f$ \rho, c_p^A, c_p^M \f$) and works with the absolute
 * temperature: its entropy holds \f$ \ln(\theta/\theta_0) \f$. A non-positive density, capacity or
 * temperature gives a finite but wrong heat, or a silent NaN.
 *
 * @param umat_name the law, for the message
 * @param props its thermomechanical props, \f$ [\rho, c_p, \ldots] \f$
 * @param T temperature at the start of the increment (kelvin)
 * @param DT temperature increment
 * @throw std::invalid_argument naming the law, the quantity and its value
 */
void check_thermal_start(const std::string &umat_name, const arma::vec &props, const double &T, const double &DT);

/**
 * @brief Whether the temperatures of an increment are admissible: finite and strictly positive
 *        at both ends. A trial state that is not asks for a step cut after the start call.
 */
inline bool thermal_state_admissible(const double &T, const double &DT) { return (T > 0.) && (T + DT > 0.) && std::isfinite(T + DT); }

/**
 * @brief Kirchhoff stress at the exit of a kernel run under the total formulation.
 *
 * A log-strain box (@p box true) returned \f$ \mathbf{T} \f$: \f$ \boldsymbol{\tau} \f$ is its
 * LogStressU2Kirchoff() image and its work \f$ \tfrac12(\mathbf{T}_n+\mathbf{T}_{n+1}):\Delta\mathbf{H} \f$
 * is already the stress power. A kernel built on \f$ \mathbf{F} \f$ returned
 * \f$ \boldsymbol{\tau} \f$ and formed \f$ \tfrac12(\mathbf{T}_n+\boldsymbol{\tau}_{n+1}):\Delta\mathbf{H} \f$:
 * @p dW is then the missing \f$ \tfrac12(\mathbf{T}_{n+1}-\boldsymbol{\tau}_{n+1}):\Delta\mathbf{H} \f$,
 * to add to the total and to the recoverable work.
 *
 * @param[in] sigma stress returned by the kernel
 * @param[in] Detot strain increment the kernel was given, \f$ \Delta\mathbf{H} \f$
 * @param[in] F1 deformation gradient at the end of the increment
 * @param[in] box true for a log-strain box, false for a kernel built on \f$ \mathbf{F} \f$
 * @param[out] dW work to add (zero for a box)
 * @return the Kirchhoff stress
 * @throws exception_inv, exception_eig_sym for a degenerate @p F1 (step cut)
 */
arma::vec total_formulation_tau(const arma::vec &sigma, const arma::vec &Detot, const arma::mat &F1, const bool &box, double &dW);

/**
 * @brief From the name of the umat, select the appropriate function to determine the mechanical response considering non-linear kinematics
 * @param rve Reference to the phase characteristics.
 * @param DR_global frame increment of the corate, in global coordinates (\f$ \Delta\mathbf{F} \f$ for corates 4 and 5)
 * @param Time value of step time at the beginning of the current increment
 * @param DTime Increment of time
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param start bolean that states if it is the beginning of the simulation (or not)
 * @param solver_type type of solver to be used (0 = Newton-Raphson)
 * @param corate_type objective rate (0 Jaumann, 1 Green-Naghdi, 2 logarithmic, 3 log_R, 4 Truesdell, 5 log_F),
 *        or corate_type_total for the total formulation: the kernel then works on \f$ \ln\mathbf{U} \f$ and its
 *        dual stress \f$ \mathbf{T} \f$ instead of \f$ \ln\mathbf{V} \f$ and \f$ \boldsymbol{\tau} \f$
 * @param tnew_dt New increment of time if the max number of iteration has not converged
 * @param material_tangent true: Lt is returned as the material tangent \f$ \partial\mathbf{S}/\partial\mathbf{E} \f$
 *        instead of the box tangent of @p corate_type. Honoured only for a kernel that
 *        material_tangent_serves() (it is then called with corate_type_material_tangent; the
 *        stress, the work and statev are unchanged); the caller checks it.
 * @details Under the logarithmic corates (2, 3, 5) the mechanical work is corrected to the true
 * work per reference volume (see Delta_work_conjugacy). Example: 
 * @code 
    bool start = false;
    double Time = 0.;
    double DTime = 0.;
    int solver_type = 0;
    
    int nstatev_smart = nstatev-7;
    vec props_smart = zeros(nprops);
    vec statev_smart = zeros(nstatev_smart);
    
    vec sigma = zeros(6);
    vec Etot = zeros(6);
    vec DEtot = zeros(6);
    mat Lt = zeros(6,6);
    mat DR = zeros(3,3);
    vec Wm = zeros(4);
    
    string umat_name(cmname);
    umat_name = umat_name.substr(0, 5);
	   
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_smart);
    rve.sptr_matprops->resize(nprops);

    abaqus2smart_M(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev_macro, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, props_macro, rve_sv_M->Wm, rve_sv_M->statev, DR, start);    
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops, props_smart);
    select_umat_M_finite(rve, DR, Time, DTime, ndi, nshr, start, solver_type, corate_type, pnewdt);
 * @endcode
*/
void select_umat_M_finite(phase_characteristics &rve, const arma::mat &DR_global,const double &Time,const double &DTime, const int &ndi, const int &nshr, bool &start, const int &solver_type, const int &corate_type, double &tnew_dt, const bool &material_tangent = false);

/**
 * @brief From the name of the umat, select the appropriate function to determine the mechanical response considering small strain assumption
 * @param rve Reference to the phase characteristics.
 * @param DR arma::mat increment of rigid body rotation
 * @param Time value of step time at the beginning of the current increment 
 * @param DTime Increment of time
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param start bolean that states if it is the beginning of the simulation (or not)
 * @param solver_type type of solver to be used (0 = Newton-Raphson)
 * @param tnew_dt New increment of time if the max number of iteration has not converged
 * @details With ndi < 3 the components outside the (ndi, nshr) state are stress-free: the law runs
 * 3D and their strain increment is solved around it (condensed_state.hpp), the global state being
 * restored before every evaluation; the stress and the tangent leave condensed on the kept
 * components (zero elsewhere), ready for smart2abaqus. No convergence: start state kept, tnew_dt < 1.
 * Example: 
 * @code 
    bool start = false;
    double Time = 0.;
    double DTime = 0.;
    int solver_type = 0;
    
    int nstatev_smart = nstatev-7;
    vec props_smart = zeros(nprops);
    vec statev_smart = zeros(nstatev_smart);
    
    vec sigma = zeros(6);
    vec Etot = zeros(6);
    vec DEtot = zeros(6);
    mat Lt = zeros(6,6);
    mat DR = zeros(3,3);
    vec Wm = zeros(4);
    
    string umat_name(cmname);
    umat_name = umat_name.substr(0, 5);
	   
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_smart);
    rve.sptr_matprops->resize(nprops);

    abaqus2smart_M(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev_macro, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, props_macro, rve_sv_M->Wm, rve_sv_M->statev, DR, start);    
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops, props_smart);
    select_umat_M(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);
 * @endcode
*/    
void select_umat_M(phase_characteristics &rve, const arma::mat &DR_global,const double &Time,const double &DTime, const int &ndi, const int &nshr, bool &start, const int &solver_type, double &tnew_dt);

#ifndef DOXYGEN_SHOULD_SKIP_THIS
/**
 * @brief Solver entry point of a thermomechanical phase: resets @p tnew_dt to 1, clears @p start once
 * \f$ t > \f$ simcoon::limit, then dispatches on @p control_type.
 * @param control_type 1: small strain (select_umat_T); 2-6: finite strain (select_umat_T_finite, with @p corate_type).
 *        Any other value throws simcoon::exception_solver.
 * @details The other arguments are those of select_umat_T / select_umat_T_finite.
 */
void run_umat_T(phase_characteristics &rve, const arma::mat &DR,const double &Time,const double &DTime, const int &ndi, const int &nshr, bool &start, const int &solver_type, const unsigned int &control_type, const int &corate_type, double &tnew_dt);

/**
 * @brief Solver entry point of a mechanical phase: resets @p tnew_dt to 1, clears @p start once
 * \f$ t > \f$ simcoon::limit, then dispatches on the control type.
 * @details Arguments in order: rve, DR, Time, DTime, ndi, nshr, start, solver_type, control_type
 * (1: select_umat_M; 2-6: select_umat_M_finite with corate_type and material_tangent; any other
 * value throws simcoon::exception_solver), corate_type, tnew_dt, material_tangent.
 */
void run_umat_M(phase_characteristics &, const arma::mat &, const double &, const double &, const int &, const int &, bool &, const int &, const unsigned int &, const int &, double &, const bool &material_tangent = false);
#endif /* DOXYGEN_SHOULD_SKIP_THIS */    
    
/**
 * @brief Transfer variables from simcoon to Abaqus format, considering a mechanical constitutive law, returoning only updated variables
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param sigma arma::vec containing the components of the stress tensor
 * @param statev_smart evolution variables in the form of an arma::vec
 * @param Wm variables related to mechanical work
 * @param Lt arma::mat containing the mechanical tangent operator
 * @details Example: 
 * @code 
	bool start = false;
	double Time = 0.;
	double DTime = 0.;
    int solver_type = 0;
    
	vec sigma = zeros(6);
	vec Etot = zeros(6);
	vec DEtot = zeros(6);
	mat Lt = zeros(6,6);
	mat DR = zeros(3,3);
    vec Wm = zeros(4);
    
	string umat_name(cmname);
	umat_name = umat_name.substr(0, 5);
	   
    unsigned int nstatev_macro = 0;
    unsigned int nprops_macro = 0;
    double psi_rve = 0.;
    double theta_rve = 0.;
    double phi_rve = 0.;
    vec props_macro = zeros(nprops);
    read_matprops(umat_name, nprops_macro, props_macro, nstatev_macro, psi_rve, theta_rve, phi_rve, path_data, materialfile);
    
    unsigned int nstatev_multi = nstatev-nstatev_macro-4;
    vec statev_macro = zeros(nstatev_macro);
    vec statev_multi(&statev[nstatev_macro+4], nstatev_multi, false, false);
    
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_macro);
    rve.sptr_matprops->resize(nprops_macro);
    
    unsigned int pos=0;
    
    statev_2_phases(rve, pos, statev_multi);
	abaqus2smart_M(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev_macro, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, props_macro, rve_sv_M->Wm, rve_sv_M->statev, DR, start);
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops_macro, props_macro);
    start = true;
    select_umat_M(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);
    phases_2_statev(statev_multi, pos, rve);
    
	smart2abaqus_M(stress, ddsdde, statev, ndi, nshr, rve_sv_M->sigma, rve_sv_M->statev, rve_sv_M->Wm, rve_sv_M->Lt);
 * @endcode
*/	
void smart2abaqus_M(double *stress, double *ddsdde, double *statev, const int &ndi, const int &nshr, const arma::vec &sigma, const arma::vec &statev_smart, const arma::vec &Wm, const arma::mat &Lt, const bool &nlgeom, const arma::vec &Etot_end);

/**
 * @brief Transfer variables from simcoon to Abaqus format, considering a mechanical constitutive law, returning all Abaqus variables
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param stran array containing total strain component (dimension ntens) at the beginning of increment
 * @param dstran array containing the component of total strain increment (dimension ntens)
 * @param time two compoenent array : first component is the value of step time at the beginning of the current increment and second component is the value of total time at the beginning of the current increment
 * @param dtime time increment
 * @param temperature temperature value at the beginning of increment
 * @param Dtemperature temperature increment
 * @param nstatev number of evolution variables
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param nprops number of material properties
 * @param props array containing material properties
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param drot rotation increment matrix (dimension 3*3)
 * @param sigma arma::vec containing the components of the stress tensor
 * @param Lt arma::mat containing the mechanical tangent operator
 * @param Etot arma::vec containing total strain component at the beginning of increment
 * @param DEtot arma::vec containing the component of total strain increment
 * @param T temperature value at the beginning of increment
 * @param DT temperature increment
 * @param Time value of step time at the beginning of the current increment 
 * @param DTime Increment of time
 * @param props_smart arma::vec containing material properties
 * @param Wm variables related to mechanical work
 * @param statev_smart evolution variables in the form of an arma::vec
 * @param DR arma::mat increment of rigid body rotation
 * @param start bolean that states if it is the beginning of the simulation (or not)
 * @details Example: 
 * @code 
	bool start = false;
	double Time = 0.;
	double DTime = 0.;
    int solver_type = 0;
    
	vec sigma = zeros(6);
	vec Etot = zeros(6);
	vec DEtot = zeros(6);
	mat Lt = zeros(6,6);
	mat DR = zeros(3,3);
    vec Wm = zeros(4);
    
	string umat_name(cmname);
	umat_name = umat_name.substr(0, 5);
	   
    unsigned int nstatev_macro = 0;
    unsigned int nprops_macro = 0;
    double psi_rve = 0.;
    double theta_rve = 0.;
    double phi_rve = 0.;
    vec props_macro = zeros(nprops);
    read_matprops(umat_name, nprops_macro, props_macro, nstatev_macro, psi_rve, theta_rve, phi_rve, path_data, materialfile);
    
    unsigned int nstatev_multi = nstatev-nstatev_macro-4;
    vec statev_macro = zeros(nstatev_macro);
    vec statev_multi(&statev[nstatev_macro+4], nstatev_multi, false, false);
    
    phase_characteristics rve;
    rve.construct(0,1);
    auto rve_sv_M = std::dynamic_pointer_cast<state_variables_M>(rve.sptr_sv_global);
    rve_sv_M->resize(nstatev_macro);
    rve.sptr_matprops->resize(nprops_macro);
    
    unsigned int pos=0;
    
    statev_2_phases(rve, pos, statev_multi);
	abaqus2smart_M(stress, ddsdde, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev_macro, statev, ndi, nshr, drot, rve_sv_M->sigma, rve_sv_M->Lt, rve_sv_M->Etot, rve_sv_M->DEtot, rve_sv_M->T, rve_sv_M->DT, Time, DTime, props_macro, rve_sv_M->Wm, rve_sv_M->statev, DR, start);
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops_macro, props_macro);
    start = true;
    select_umat_M(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);
    phases_2_statev(statev_multi, pos, rve);
    
	smart2abaqus_M(stress, ddsdde, statev, ndi, nshr, rve_sv_M->sigma, rve_sv_M->statev, rve_sv_M->Wm, rve_sv_M->Lt);
 * @endcode
*/ 
void smart2abaqus_M_full(double *stress, double *ddsdde, double *stran, double *dstran, double *time, double &dtime, double &temperature, double &Dtemperature, int &nprops, double *props,  int &nstatev, double *statev, const int &ndi, const int &nshr, double *drot, const arma::vec &sigma, const arma::mat &Lt, const arma::vec &Etot, const arma::vec &DEtot, const double &T, const double &DT, const double &Time, const double &DTime, const arma::vec &props_smart, const arma::vec &Wm, const arma::vec &statev_smart, const arma::mat &DR, bool &start);

/**
 * @brief Transfer variables from simcoon to Abaqus format, considering a mechanical constitutive law, returning all Abaqus variables
 * @param stress array containing the components of the stress tensor (dimension ntens)
 * @param ddsdde array containing the mechanical tangent operator (dimension ntens*ntens)
 * @param ddsddt array containing the mechanical/thermal tangent operator
 * @param drplde array containing the heat source/strain tangent operator
 * @param drpldt array containing the heat source/temperature tangent operator
 * @param rpl Volumetric heat generation per unit time at the end of the increment caused by mechanical work
 * @param statev array containing the evolution variables (dimension nstatev)
 * @param ndi number of direct stress components
 * @param nshr number of shear stress components
 * @param sigma arma::vec containing the components of the stress tensor
 * @param statev_smart evolution variables in the form of an arma::vec
 * @param r Volumetric heat generation per unit time (total, storage included): the kernel's heat of the
 *        increment divided by the time increment
 * @param Wm variables related to mechanical work
 * @param Wt variables related to thermal work 
 * @param dSdE arma::mat containing the mechanical tangent operator
 * @param dSdT arma::vec, the stress-temperature derivative (6)
 * @param drpldE arma::vec, the heat source-strain derivative (6)
 * @param drpldT the heat source-temperature derivative
 * @details Example: 
 * @code 
    bool start = false;
    double Time = 0.;
    double DTime = 0.;
    int solver_type = 0;
    
    int nstatev_smart = nstatev - 7 - make_condensed_state(ndi, nshr).C.n_elem;   // Wm, Wt, free strain (ndi < 3), law
    vec props_smart = zeros(nprops);
    vec statev_smart = zeros(nstatev_smart);
    
    vec sigma = zeros(6);
    vec Etot = zeros(6);
    vec DEtot = zeros(6);
    mat dSdE = zeros(6,6);
    vec dSdT = zeros(6);
    vec drpldE = zeros(6);
    double drpldT = 0.;
    mat DR = zeros(3,3);
    vec Wm = zeros(4);
    vec Wt = zeros(3);
    
    string umat_name(cmname);
    umat_name = umat_name.substr(0, 5);
	   
    phase_characteristics rve;
    rve.construct(0,2);
    auto rve_sv_T = std::dynamic_pointer_cast<state_variables_T>(rve.sptr_sv_global);
    rve_sv_T->resize(nstatev_smart);
    rve.sptr_matprops->resize(nprops);

    
    abaqus2smart_T(stress, ddsdde, ddsddt, drplde, drpldt, stran, dstran, time, dtime, temperature, Dtemperature, nprops, props, nstatev, statev, ndi, nshr, drot, rve_sv_T->sigma, rve_sv_T->dSdE, rve_sv_T->dSdT, rve_sv_T->drdE, rve_sv_T->drdT, rve_sv_T->Etot, rve_sv_T->DEtot, rve_sv_T->T, rve_sv_T->DT, Time, DTime, props_smart, rve_sv_T->Wm, rve_sv_T->Wt, rve_sv_T->statev, DR, start);
    
    rve.sptr_matprops->update(0, umat_name, 1., 0., 0., 0., nprops, props_smart);
    select_umat_T(rve, DR, Time, DTime, ndi, nshr, start, solver_type, pnewdt);

    // r is the heat of the increment; Abaqus takes the rates
    const double inv_dtime = (dtime > simcoon::iota) ? 1./dtime : 0.;
    smart2abaqus_T(stress, ddsdde, ddsddt, drplde, drpldt, rpl, statev, ndi, nshr, rve_sv_T->sigma, rve_sv_T->statev, rve_sv_T->r*inv_dtime, rve_sv_T->Wm, rve_sv_T->Wt, rve_sv_T->dSdE, rve_sv_T->dSdT, rve_sv_T->drdE*inv_dtime, rve_sv_T->drdT*inv_dtime);
 * @endcode
*/ 
void smart2abaqus_T(double *stress, double *ddsdde, double *ddsddt, double *drplde, double &drpldt, double &rpl, double *statev, const int &ndi, const int &nshr, const arma::vec &sigma, const arma::vec &statev_smart, const double &r, const arma::vec &Wm, const arma::vec &Wt, const arma::mat &dSdE, const arma::vec &dSdT, const arma::vec &drpldE, const double &drpldT, const bool &nlgeom, const arma::vec &Etot_end);
            

/** @} */ // end of umat_mechanical group

} //namespace simcoon
