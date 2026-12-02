
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <string>
#include <simcoon/python_wrappers/arma_to_numpy.hpp>
#include <simcoon/python_wrappers/numpy_to_arma.hpp>
#include <armadillo>

#include <simcoon/python_wrappers/parallel_nogil.hpp>
#include <simcoon/slice_view.hpp>
#include <simcoon/exception.hpp>
#include <simcoon/Simulation/Maths/rotation.hpp>
#include <simcoon/parameter.hpp>
#include <simcoon/Continuum_mechanics/Functions/objective_rates.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/objective_rates.hpp>
#include <simcoon/Continuum_mechanics/Functions/transfer.hpp>

using namespace std;
using namespace arma;
namespace py=pybind11;

namespace simpy {

//This function computes the logarithmic strain velocity and the logarithmic spin, along with the correct rotation increment
py::tuple logarithmic(const py::array_t<double> &F0, const py::array_t<double> &F1, const double &DTime, const bool &copy) {
    mat F0_cpp = simpy::numpy_to_arma::arr_to_mat(F0);
    mat F1_cpp = simpy::numpy_to_arma::arr_to_mat(F1);
    mat DR = zeros(3,3);
    mat D = zeros(3,3);
    mat Omega = zeros(3,3);
    simcoon::logarithmic(DR, D, Omega, DTime, F0_cpp, F1_cpp);
    return py::make_tuple(simpy::arma_to_numpy::mat_to_arr(D, copy), simpy::arma_to_numpy::mat_to_arr(DR, copy), simpy::arma_to_numpy::mat_to_arr(Omega, copy));
}

//This function computes the logarithmic strain velocity and the logarithmic spin, along with the correct rotation increment
py::tuple logarithmic_R(const py::array_t<double> &F0, const py::array_t<double> &F1, const double &DTime, const bool &copy) {
    mat F0_cpp = simpy::numpy_to_arma::arr_to_mat(F0);
    mat F1_cpp = simpy::numpy_to_arma::arr_to_mat(F1);
    mat DR = zeros(3,3);
    mat D = zeros(3,3);
    mat N_1 = zeros(3,3);
    mat N_2 = zeros(3,3);    
    mat Omega = zeros(3,3);
    // C++ signature order is (DR, N_1, N_2, D, Omega) — a positional swap
    // here silently mislabels the returned tensors (all args are mat&).
    simcoon::logarithmic_R(DR, N_1, N_2, D, Omega, DTime, F0_cpp, F1_cpp);
    return py::make_tuple(simpy::arma_to_numpy::mat_to_arr(D, copy), simpy::arma_to_numpy::mat_to_arr(DR, copy), simpy::arma_to_numpy::mat_to_arr(Omega, copy), simpy::arma_to_numpy::mat_to_arr(N_1, copy), simpy::arma_to_numpy::mat_to_arr(N_2, copy));
}

//Log-strain concentration tensors A^R (rotated / log_R) and A^F (convected / log_F), 6x6 Voigt
py::array_t<double> A_R(const py::array_t<double> &F, const bool &copy) {
    mat F_cpp = simpy::numpy_to_arma::arr_to_mat(F);
    mat AR = simcoon::A_R(F_cpp);
    return simpy::arma_to_numpy::mat_to_arr(AR, copy);
}
py::array_t<double> A_F(const py::array_t<double> &F, const bool &copy) {
    mat F_cpp = simpy::numpy_to_arma::arr_to_mat(F);
    mat AF = simcoon::A_F(F_cpp);
    return simpy::arma_to_numpy::mat_to_arr(AF, copy);
}


//This function computes the logarithmic strain velocity and the logarithmic spin, along with the correct rotation increment
py::tuple objective_rate(const std::string& corate_name, const py::array_t<double> &F0, const py::array_t<double> &F1, const double &DTime, const bool &return_de, const unsigned int &n_threads) {
    static const std::map<string, int> list_corate = { {"jaumann",0},{"green_naghdi",1},{"logarithmic",2},{"logarithmic_R",3},{"truesdell",4},{"logarithmic_F",5}, {"gn",1},{"log",2},{"log_R",3},{"log_F",5}};
    // guarded lookup: operator[] would default-insert 0 = jaumann, silently computing
    // a DIFFERENT objective rate for a misspelled name instead of reporting it
    const auto it_corate = list_corate.find(corate_name);
    if (it_corate == list_corate.end()) {
        throw std::invalid_argument("objective_rate: unknown corate name '" + corate_name
                                    + "'. Valid: jaumann, green_naghdi (gn), logarithmic (log), "
                                      "logarithmic_R (log_R), truesdell, logarithmic_F (log_F)");
    }
    const int corate = it_corate->second;

    // Kinematics and strain increment both come from the solver's dispatchers, so that the
    // increment returned here accumulates to the same strain as in the solver.
    if (F1.ndim() == 2) {            
        if (F0.ndim() != 2) {
            throw std::invalid_argument("the number of dim of F1 should be the same as F0");
        }

        mat F0_cpp = simpy::numpy_to_arma::arr_to_mat_view(F0);
        mat F1_cpp = simpy::numpy_to_arma::arr_to_mat_view(F1);
        mat DR = zeros(3,3);
        mat D = zeros(3,3);
        mat Omega = zeros(3,3); 
        mat De;
        if (return_de)   // one spectral pass for the kinematics and the increment
            simcoon::corate_kinematics(corate, DR, D, Omega, De, F0_cpp, F1_cpp, DTime);
        else
            simcoon::corate_kinematics(corate, DR, D, Omega, F0_cpp, F1_cpp, DTime);

        if (return_de) {
            vec de = simcoon::t2v_strain(De);
            return py::make_tuple(simpy::arma_to_numpy::col_to_arr(de,false), simpy::arma_to_numpy::mat_to_arr(D, false), simpy::arma_to_numpy::mat_to_arr(DR, false), simpy::arma_to_numpy::mat_to_arr(Omega, false));
        }
        else{
            return py::make_tuple(simpy::arma_to_numpy::mat_to_arr(D, false), simpy::arma_to_numpy::mat_to_arr(DR, false), simpy::arma_to_numpy::mat_to_arr(Omega, false));
        }
        
    }
    else if (F1.ndim() == 3) {
        cube F1_cpp = simpy::numpy_to_arma::arr_to_cube_view(F1);
        int nb_points = F1_cpp.n_slices;
        cube DR(3,3,nb_points);
        cube D(3,3,nb_points);            
        cube Omega = zeros(3,3, nb_points); 	
        mat de;
        if(return_de) {
            de.set_size(6,nb_points);
        }

        // F0: one for all points (2-D array or a single slice) or one per point
        mat F0_one;
        cube F0_cpp;
        if (F0.ndim() == 2) {
            F0_one = simpy::numpy_to_arma::arr_to_mat_view(F0);
        }
        else {
            F0_cpp = simpy::numpy_to_arma::arr_to_cube_view(F0);
            if (F0_cpp.n_slices == 1) {
                F0_one = F0_cpp.slice(0);
            }
        }
        const bool F0_per_point = F0_one.is_empty();
        // checked here, in serial context, instead of aliasing past the numpy buffers
        if (F1_cpp.n_rows != 3 || F1_cpp.n_cols != 3
                || (F0_per_point && (F0_cpp.n_rows != 3 || F0_cpp.n_cols != 3 || F0_cpp.n_slices != F1_cpp.n_slices))
                || (!F0_per_point && (F0_one.n_rows != 3 || F0_one.n_cols != 3))) {
            throw std::invalid_argument("objective_rate: F1 must be (3, 3, N) and F0 (3, 3), (3, 3, 1) or (3, 3, N)");
        }

        parallel_for_nogil(nb_points, [&](int pt) {
            // slice aliases: never Cube::slice in the parallel region (slice_view.hpp)
            const mat F0_s = F0_per_point ? simcoon::slice_view(F0_cpp, pt) : mat();
            const mat &F0_pt = F0_per_point ? F0_s : F0_one;
            const mat F1_pt = simcoon::slice_view(F1_cpp, pt);
            mat DR_pt = simcoon::slice_view(DR, pt), D_pt = simcoon::slice_view(D, pt), Omega_pt = simcoon::slice_view(Omega, pt);
            if (return_de) {   // one spectral pass for the kinematics and the increment
                mat De;
                simcoon::corate_kinematics(corate, DR_pt, D_pt, Omega_pt, De, F0_pt, F1_pt, DTime);
                vec de_col = de.unsafe_col(pt);
                de_col = simcoon::t2v_strain(De);
            }
            else {
                simcoon::corate_kinematics(corate, DR_pt, D_pt, Omega_pt, F0_pt, F1_pt, DTime);
            }
        }, n_threads);
        if (return_de){	                     
            return py::make_tuple(simpy::arma_to_numpy::mat_to_arr(de, false), simpy::arma_to_numpy::cube_to_arr(D, false), simpy::arma_to_numpy::cube_to_arr(DR, false), simpy::arma_to_numpy::cube_to_arr(Omega, false));
        }
        else{
            return py::make_tuple(simpy::arma_to_numpy::cube_to_arr(D, false), simpy::arma_to_numpy::cube_to_arr(DR, false), simpy::arma_to_numpy::cube_to_arr(Omega, false));
        }        
    }
}

//This function computes the gradient of displacement (Eulerian) from the deformation gradient 
py::array_t<double> Delta_log_strain(const py::array_t<double> &D, const py::array_t<double> &Omega, const double &DTime, const bool &copy) {
    mat D_cpp = simpy::numpy_to_arma::arr_to_mat(D);
    mat Omega_cpp = simpy::numpy_to_arma::arr_to_mat(Omega);
    mat Delta_log_strain = simcoon::Delta_log_strain(D_cpp, Omega_cpp, DTime);
    return simpy::arma_to_numpy::mat_to_arr(Delta_log_strain, copy);
}

// Converts a tangent modulus between the box, material and spatial forms. Every key is the
// name of the simcoon function it calls: Dtau* keys work on the Kirchhoff measure (no J),
// Dsigma* keys on the Cauchy measure (1/J).
py::array_t<double> Lt_convert(const py::array_t<double> &Lt, const py::array_t<double> &F, const py::array_t<double> &stress, const std::string &converter_key, const unsigned int &n_threads) {
    static const std::map<string, int> list_Lt_convert = {
        // Kirchhoff tangent (the box a UMAT returns, or a Lie tangent of tau) -> dS/dE
        {"Dtau_LieDD_2_DSDE",0}, {"DtauDe_2_DSDE",1}, {"DtauDe_JaumannDD_2_DSDE",2}, {"DtauDe_GreenNaghdiDD_2_DSDE",6}, {"DTDH_2_DSDE",11},
        // dS/dE -> Kirchhoff spatial tangent: exact inverses of the keys above
        {"DSDE_2_Dtau_LieDD",12}, {"DSDE_2_Dtau_JaumannDD",13}, {"DSDE_2_Dtau_GreenNaghdiDD",14}, {"DSDE_2_Dtau_logarithmicDD",15},
        // dS/dE -> Cauchy spatial tangent, and changes of objective rate on the Cauchy measure
        {"DSDE_2_Dsigma_GreenNaghdiDD",7}, {"DSDE_2_Dsigma_JaumannDD",8}, {"DSDE_2_Dsigma_LieDD",9}, {"DSDE_2_Dsigma_logarithmicDD",10},
        {"Dsigma_LieDD_Dsigma_JaumannDD",3}, {"Dsigma_LieDD_Dsigma_GreenNaghdiDD",4}, {"Dsigma_LieDD_Dsigma_logarithmicDD",5}};
    // former names of the Kirchhoff keys: they never applied the Cauchy (J) scaling
    static const std::map<string, string> renamed_keys = {
        {"Dsigma_LieDD_2_DSDE","Dtau_LieDD_2_DSDE"}, {"DsigmaDe_2_DSDE","DtauDe_2_DSDE"},
        {"DsigmaDe_JaumannDD_2_DSDE","DtauDe_JaumannDD_2_DSDE"}, {"DsigmaDe_GreenNaghdiDD_2_DSDE","DtauDe_GreenNaghdiDD_2_DSDE"}};
    std::string key = converter_key;
    const auto it_renamed = renamed_keys.find(key);
    if (it_renamed != renamed_keys.end()) {
        const std::string message = "Lt_convert: the key '" + key + "' is renamed '" + it_renamed->second
            + "': it converts a Kirchhoff tangent (no J factor). The former name is deprecated.";
        if (PyErr_WarnEx(PyExc_DeprecationWarning, message.c_str(), 1) < 0) {
            throw py::error_already_set();
        }
        key = it_renamed->second;
    }
    // guarded lookup: operator[] would default-insert 0, so a misspelled key silently
    // performed a DIFFERENT conversion and returned a plausible-looking wrong tangent.
    const auto it_convert = list_Lt_convert.find(key);
    if (it_convert == list_Lt_convert.end()) {
        std::string valid;
        for (const auto &kv : list_Lt_convert) { valid += (valid.empty() ? "" : ", ") + kv.first; }
        throw std::invalid_argument("Lt_convert: unknown converter key '" + converter_key
                                    + "'. Valid: " + valid);
    }
    const int select = it_convert->second;

    // stress is always the Cauchy stress: the Kirchhoff keys promote it (tau = J*sigma).
    auto convert_pt = [select](const mat &Lt_pt, const mat &F_pt, const mat &sig_pt) -> mat {
        double Jdet = det(F_pt);
        mat tau = Jdet*sig_pt;                 // Kirchhoff = J * Cauchy (both spatial)
        switch (select) {
            // Kirchhoff tangent -> material dS/dE
            case 0:  return simcoon::Dtau_LieDD_2_DSDE(Lt_pt, F_pt);
            case 1:  return simcoon::DtauDe_2_DSDE(Lt_pt, F_pt, tau);
            case 2:  return simcoon::DtauDe_JaumannDD_2_DSDE(Lt_pt, F_pt, tau);
            case 6:  return simcoon::DtauDe_GreenNaghdiDD_2_DSDE(Lt_pt, F_pt, tau);
            case 11: return simcoon::DtauDe_corate_2_DSDE(Lt_pt, simcoon::corate_type_total, F_pt, tau);   // total formulation: box dT/dH
            // material dS/dE -> Kirchhoff spatial tangent
            case 12: return simcoon::DSDE_2_Dtau_LieDD(Lt_pt, F_pt);
            case 13: return simcoon::DSDE_2_Dtau_JaumannDD(Lt_pt, F_pt, tau);
            case 14: return simcoon::DSDE_2_Dtau_GreenNaghdiDD(Lt_pt, F_pt, tau);
            case 15: return simcoon::DSDE_2_Dtau_logarithmicDD(Lt_pt, F_pt, tau);
            // Cauchy spatial tangent (dsigma/dD, 1/J)
            case 3:  return simcoon::Dsigma_LieDD_Dsigma_JaumannDD(Lt_pt, sig_pt);
            case 4:  return simcoon::Dsigma_LieDD_Dsigma_GreenNaghdiDD(Lt_pt, F_pt, sig_pt);
            case 5:  return simcoon::Dsigma_LieDD_Dsigma_logarithmicDD(Lt_pt, F_pt, sig_pt);
            case 7:  return simcoon::DSDE_2_Dsigma_GreenNaghdiDD(Lt_pt, F_pt, sig_pt);
            case 8:  return simcoon::DSDE_2_Dsigma_JaumannDD(Lt_pt, F_pt, sig_pt);
            case 9:  return simcoon::DSDE_2_Dsigma_LieDD(Lt_pt, F_pt);
            case 10: return simcoon::DSDE_2_Dsigma_logarithmicDD(Lt_pt, F_pt, sig_pt);
        }
        return Lt_pt;
    };

    if (Lt.ndim() == 2) {
        if ((F.ndim() != 2) || (stress.ndim() != 1))  {
            throw std::invalid_argument("the number of dim of Lt, F and stress are not consistent");
        }
        mat F_cpp = simpy::numpy_to_arma::arr_to_mat_view(F);
        mat Lt_cpp = simpy::numpy_to_arma::arr_to_mat_view(Lt);
        vec stress_v = simpy::numpy_to_arma::arr_to_col_view(stress);
        mat sig_cpp = simcoon::v2t_stress(stress_v);
        mat Lt_converted = convert_pt(Lt_cpp, F_cpp, sig_cpp);
        return simpy::arma_to_numpy::mat_to_arr(Lt_converted, false);
    }
    else if (Lt.ndim() == 3) {
        cube F_cpp = simpy::numpy_to_arma::arr_to_cube_view(F);
        cube Lt_cpp = simpy::numpy_to_arma::arr_to_cube_view(Lt);
        mat stress_cpp = simpy::numpy_to_arma::arr_to_mat_view(stress);
        const int nb_points = Lt_cpp.n_slices;
        if (F_cpp.n_slices != Lt_cpp.n_slices || stress_cpp.n_cols != Lt_cpp.n_slices) {
            throw std::invalid_argument("Lt_convert: Lt, F and stress must carry one entry per point");
        }
        cube Lt_converted(6, 6, nb_points, fill::none);   // every slice written below
        // one point per item, own output slice: parallel, GIL released (6x6 allocations)
        parallel_for_nogil(nb_points, [&](int pt) {
            mat out_pt = simcoon::slice_view(Lt_converted, pt);
            out_pt = convert_pt(simcoon::slice_view(Lt_cpp, pt), simcoon::slice_view(F_cpp, pt),
                                simcoon::v2t_stress(stress_cpp.unsafe_col(pt)));
        }, n_threads);
        return simpy::arma_to_numpy::cube_to_arr(Lt_converted, false);
    }
    throw std::invalid_argument("Lt.ndim() must be 2 or 3");
}


} //namepsace simpy
