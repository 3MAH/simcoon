#include <armadillo>
#include <simcoon/parameter.hpp>
#include <simcoon/Continuum_mechanics/Umat/umat_smart.hpp>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <simcoon/exception.hpp>

#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/constitutive.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/contimech.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/transfer.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/stress.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/criteria.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/damage.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/hyperelastic.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/recovery_props.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/sma.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/Leff.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/kinematics.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/objective_rates.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/umat.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/pyumat.hpp>
// #include <simcoon/python_wrappers/Libraries/Continuum_mechanics/RunUmat.hpp>

#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/tensor.hpp>
#include <simcoon/python_wrappers/Libraries/Maths/rotation.hpp>
#include <simcoon/python_wrappers/Libraries/Maths/lagrange.hpp>
#include <simcoon/python_wrappers/Libraries/Homogenization/eshelby.hpp>

#include <simcoon/python_wrappers/Libraries/Solver/solver_run.hpp>

#include <simcoon/docs/Libraries/Continuum_mechanics/doc_constitutive.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_contimech.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_criteria.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_damage.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_kinematics.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_recovery_props.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_sma.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_transfer.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_stress.hpp>
#include <simcoon/docs/Libraries/Continuum_mechanics/doc_hyperelastic.hpp>

#include <simcoon/docs/Libraries/Homogenization/doc_eshelby.hpp>

using namespace std;
using namespace arma;
using namespace simpy;

using namespace pybind11::literals;

PYBIND11_MODULE(_core, m)
{
    m.doc() = "simcoon C++ core: constitutive laws, continuum mechanics, homogenization and the in-memory solver";

    // Create a Python-visible base exception for all simcoon errors.
    // Using simcoon::simcoon_error (not std::runtime_error) so that the global
    // pybind11 exception translator only catches simcoon exceptions, not those
    // from other pybind11 modules like matplotlib's ft2font.
    py::object SimcoonError = py::register_exception<simcoon::simcoon_error>(m, "SimcoonError", PyExc_RuntimeError);

    // Register the exception translator
    py::register_exception<simcoon::exception_eig_sym>(m, "CppExceptionEigSym", SimcoonError.ptr());
    py::register_exception<simcoon::exception_det>(m, "CppExceptionDet", SimcoonError.ptr());
    py::register_exception<simcoon::exception_inv>(m, "CppExceptionInv", SimcoonError.ptr());
    py::register_exception<simcoon::exception_sqrtmat_sympd>(m, "CppExceptionSqrtMatSym", SimcoonError.ptr());
    py::register_exception<simcoon::exception_logmat_sympd>(m, "CppExceptionLogMatSym", SimcoonError.ptr());
    py::register_exception<simcoon::exception_expmat_sym>(m, "CppExceptionExpMatSym", SimcoonError.ptr());
    py::register_exception<simcoon::exception_powmat>(m, "CppExceptionPowMat", SimcoonError.ptr());
    py::register_exception<simcoon::exception_solver>(m, "CppExceptionSolver", SimcoonError.ptr());

    // Python-callback UMAT ('PYEXT'): StepCut, register/unregister/has_python_umat
    init_pyumat(m);

    // Register the from-python converters for constitutive.hpp
    m.def("Ireal", &Ireal, "copy"_a = true, simcoon_docs::Ireal);
    m.def("Ivol", &Ivol, "copy"_a = true, simcoon_docs::Ivol);
    m.def("Idev", &Idev, "copy"_a = true, simcoon_docs::Idev);
    m.def("Ireal2", &Ireal2, "copy"_a = true, simcoon_docs::Ireal2);
    m.def("Idev2", &Idev2, "copy"_a = true, simcoon_docs::Idev2);
    m.def("Ith", &Ith, "copy"_a = true, simcoon_docs::Ith);
    m.def("Ir2", &Ir2, "copy"_a = true, simcoon_docs::Ir2);
    m.def("Ir05", &Ir05, "copy"_a = true, simcoon_docs::Ir05);
    m.def("L_iso", &L_iso, "props"_a, "conv"_a, "copy"_a = true, simcoon_docs::L_iso);
    m.def("M_iso", &M_iso, "props"_a, "conv"_a, "copy"_a = true, simcoon_docs::M_iso);
    m.def("L_cubic", &L_cubic, "props"_a, "conv"_a, "copy"_a = true, simcoon_docs::L_cubic);
    m.def("M_cubic", &M_cubic, "props"_a, "conv"_a, "copy"_a = true, simcoon_docs::M_cubic);
    m.def("L_ortho", &L_ortho, "props"_a, "conv"_a, "copy"_a = true, simcoon_docs::L_ortho);
    m.def("M_ortho", &M_ortho, "props"_a, "conv"_a, "copy"_a = true, simcoon_docs::M_ortho);
    m.def("L_isotrans", &L_isotrans, "props"_a, "axis"_a, "copy"_a = true, simcoon_docs::L_isotrans);
    m.def("M_isotrans", &M_isotrans, "props"_a, "axis"_a, "copy"_a = true, simcoon_docs::M_isotrans);
    m.def("H_iso", &H_iso, "props"_a, "copy"_a = true, simcoon_docs::H_iso);

    // Register the from-python converters for contimech
    m.def("sph", &sph, "input"_a, "copy"_a = true, simcoon_docs::sph);
    m.def("dev", &dev, "input"_a, "copy"_a = true, simcoon_docs::dev);    
    m.def("tr", &tr, "input"_a, simcoon_docs::tr);
    m.def("Mises_stress", &Mises_stress, "input"_a, simcoon_docs::Mises_stress);
    m.def("eta_stress", &eta_stress, "input"_a, "copy"_a = true, simcoon_docs::eta_stress);
    m.def("eta_norm_stress", &eta_norm_stress, "input"_a, "copy"_a = true, simcoon_docs::eta_norm_stress);
    m.def("eta_norm_strain", &eta_norm_strain, "input"_a, "copy"_a = true, simcoon_docs::eta_norm_strain);
    m.def("norm_stress", &norm_stress, "input"_a, simcoon_docs::norm_stress);
    m.def("norm_strain", &norm_strain, "input"_a, simcoon_docs::norm_strain);
    m.def("Mises_strain", &Mises_strain, "input"_a, simcoon_docs::Mises_strain);
    m.def("eta_strain", &eta_strain, "input"_a, "copy"_a = true, simcoon_docs::eta_strain);
    m.def("J2_stress", &J2_stress, "input"_a, simcoon_docs::J2_stress);
    m.def("J2_strain", &J2_strain, "input"_a, simcoon_docs::J2_strain);
    m.def("J3_stress", &J3_stress, "input"_a, simcoon_docs::J3_stress);
    m.def("J3_strain", &J3_strain, "input"_a, simcoon_docs::J3_strain);
    m.def("Macaulay_p", &Macaulay_p, "value"_a, simcoon_docs::Macaulay_p);
    m.def("Macaulay_n", &Macaulay_n, "value"_a, simcoon_docs::Macaulay_n);
    m.def("sign", &simpy::sign, "value"_a, simcoon_docs::sign);
    m.def("normal_ellipsoid", &normal_ellipsoid, "u"_a, "v"_a, "a1"_a, "a2"_a, "a3"_a, "copy"_a = true, simcoon_docs::normal_ellipsoid);
    m.def("curvature_ellipsoid", &curvature_ellipsoid, "u"_a, "v"_a, "a1"_a, "a2"_a, "a3"_a, simcoon_docs::curvature_ellipsoid);
    m.def("sigma_int", &sigma_int, "input"_a, "u"_a, "v"_a, "a1"_a, "a2"_a, "a3"_a, "copy"_a = true, simcoon_docs::sigma_int);
    m.def("p_ikjl", &p_ikjl, "normal"_a, "copy"_a = true, simcoon_docs::p_ikjl);
    m.def("auto_sym_dyadic", &auto_sym_dyadic, "input"_a, "copy"_a = true, simcoon_docs::auto_sym_dyadic);
    m.def("sym_dyadic", &sym_dyadic, "a"_a, "b"_a, "copy"_a = true, simcoon_docs::sym_dyadic);
    m.def("auto_dyadic", &auto_dyadic, "input"_a, "copy"_a = true, simcoon_docs::auto_dyadic);
    m.def("dyadic_4vectors_sym", &dyadic_4vectors_sym, "n_a"_a, "n_b"_a, "conv"_a, "copy"_a = true, simcoon_docs::dyadic_4vectors_sym);
    m.def("dyadic", &dyadic, "a"_a, "b"_a, "copy"_a = true, simcoon_docs::dyadic);
    m.def("auto_sym_dyadic_operator", &auto_sym_dyadic_operator, "input"_a, "copy"_a = true, simcoon_docs::auto_sym_dyadic_operator);
    m.def("sym_dyadic_operator", &sym_dyadic_operator, "a"_a, "b"_a, "copy"_a = true, simcoon_docs::sym_dyadic_operator);
    m.def("dyadic", &dyadic, "a"_a, "b"_a, "copy"_a = true, simcoon_docs::dyadic);

    // Register the from-python converters for criteria
    m.def("Drucker_stress", &Drucker_stress, "input"_a, "props"_a, simcoon_docs::Drucker_stress);
    m.def("dDrucker_stress", &dDrucker_stress, "input"_a, "props"_a, "copy"_a = true, simcoon_docs::dDrucker_stress);
    m.def("Tresca_stress", &Tresca_stress, "input"_a, simcoon_docs::Tresca_stress);
    m.def("dTresca_stress", &dTresca_stress, "input"_a, "copy"_a = true, simcoon_docs::dTresca_stress);
    m.def("P_Ani", &P_Ani, "props"_a, "copy"_a = true, simcoon_docs::P_Ani);
    m.def("P_Hill", &P_Hill, "props"_a, "copy"_a = true, simcoon_docs::P_Hill);
    m.def("P_DFA", &P_DFA, "props"_a, "copy"_a = true, simcoon_docs::P_DFA);
    m.def("Hill_stress", &Hill_stress, "input"_a, "props"_a, simcoon_docs::Hill_stress);
    m.def("dHill_stress", &dHill_stress, "input"_a, "props"_a, "copy"_a = true, simcoon_docs::dHill_stress);
    m.def("Ani_stress", &Ani_stress, "input"_a, "props"_a, simcoon_docs::Ani_stress);
    m.def("dAni_stress", &dAni_stress, "input"_a, "props"_a, "copy"_a = true, simcoon_docs::dAni_stress);
    m.def("DFA_stress", &DFA_stress, "input"_a, "props"_a, simcoon_docs::DFA_stress);
    m.def("dDFA_stress", &dDFA_stress, "input"_a, "props"_a, "copy"_a = true, simcoon_docs::dDFA_stress);
    m.def("Eq_stress", &Eq_stress, "input"_a, "criteria"_a, "props"_a, simcoon_docs::Eq_stress);
    m.def("dEq_stress", &dEq_stress, "input"_a, "criteria"_a, "props"_a, "copy"_a = true, simcoon_docs::dEq_stress);

    // register the damage library
    m.def("damage_weibull", &damage_weibull, "stress"_a, "damage"_a, "alpha"_a, "beta"_a, "DTime"_a, "criterion"_a = "vonmises", simcoon_docs::damage_weibull);
    m.def("damage_kachanov", &damage_kachanov, "stress"_a, "strain"_a, "damage"_a, "A0"_a, "r"_a, "criterion"_a, simcoon_docs::damage_kachanov);
    m.def("damage_miner", &damage_miner, "S_max"_a, "S_mean"_a, "S_ult"_a, "b"_a, "B0"_a, "beta"_a, "Sl_0"_a = 0., simcoon_docs::damage_miner);
    m.def("damage_manson", &damage_manson, "S_amp"_a, "C2"_a, "gamma2"_a, simcoon_docs::damage_manson);

    // unified SMA laws
    m.def("sma_dissipation_limit", &sma_dissipation_limit, "umat_name"_a, "props"_a, "thermomechanical"_a = false, simcoon_docs::sma_dissipation_limit);

    // Register the from-python converters for recovery_props
    m.def("check_symetries", &check_symetries, "input"_a, "tol"_a, simcoon_docs::check_symetries);
    m.def("L_iso_props", &L_iso_props, "input"_a, simcoon_docs::L_iso_props);
    m.def("M_iso_props", &M_iso_props, "input"_a, simcoon_docs::M_iso_props);
    m.def("L_isotrans_props", &L_isotrans_props, "input"_a, "axis"_a, simcoon_docs::L_isotrans_props);
    m.def("M_isotrans_props", &M_isotrans_props, "input"_a, "axis"_a, simcoon_docs::M_isotrans_props);
    m.def("L_cubic_props", &L_cubic_props, "input"_a, simcoon_docs::L_cubic_props);
    m.def("M_cubic_props", &M_cubic_props, "input"_a, simcoon_docs::M_cubic_props);
    m.def("L_ortho_props", &L_ortho_props, "input"_a, simcoon_docs::L_ortho_props);
    m.def("M_ortho_props", &M_ortho_props, "input"_a, simcoon_docs::M_ortho_props);
    m.def("M_aniso_props", &M_aniso_props, "input"_a, simcoon_docs::M_aniso_props);

    // Register the L_eff for composites
    m.def("L_eff", &L_eff, "umat_name"_a, "props"_a, "nstatev"_a, "orientation"_a = pybind11::none(), "phases"_a = pybind11::none(), "Elastic stiffness tensor of a (composite) material in the global frame. `orientation` is the material frame as a {psi, theta, phi} dict in degrees (None: identity), `phases` the sub-phases of a mean-field model as dicts; simcoon.L_eff wraps this for Rotation objects and phase dataclasses");

    // Register the from-python converters for kinematics
    m.def("ER_to_F", &ER_to_F, "E"_a, "R"_a, "copy"_a = true, simcoon_docs::ER_to_F);
    m.def("eR_to_F", &eR_to_F, "e"_a, "R"_a, "copy"_a = true, simcoon_docs::eR_to_F);
    m.def("G_UdX", &G_UdX, "F"_a, "copy"_a = true, simcoon_docs::G_UdX);
    m.def("G_Udx", &G_Udx, "F"_a, "copy"_a = true, simcoon_docs::G_Udx);
    m.def("G_UdX_to_F", &G_UdX_to_F, "G"_a, "return_J"_a = false, "n_threads"_a = 4, simcoon_docs::G_UdX_to_F);
    m.def("R_Cauchy_Green", &R_Cauchy_Green, "F"_a, "copy"_a = true, simcoon_docs::R_Cauchy_Green);
    m.def("L_Cauchy_Green", &L_Cauchy_Green, "F"_a, "copy"_a = true, simcoon_docs::L_Cauchy_Green);
    m.def("RU_decomposition", &RU_decomposition, "F"_a, "copy"_a = true, simcoon_docs::RU_decomposition);
    m.def("VR_decomposition", &VR_decomposition, "F"_a, "copy"_a = true, simcoon_docs::VR_decomposition);
    m.def("Inv_X", &Inv_X, "input"_a, "copy"_a = true, simcoon_docs::Inv_X);
    m.def("Cauchy", &Cauchy, "F"_a, "copy"_a = true, simcoon_docs::Cauchy);
    m.def("Green_Lagrange", &Green_Lagrange, "F"_a, "copy"_a = true, simcoon_docs::Green_Lagrange);
    m.def("Euler_Almansi", &Euler_Almansi, "F"_a, "copy"_a = true, simcoon_docs::Euler_Almansi);
    m.def("Log_strain", &Log_strain, "F"_a, "voigt_form"_a = false, "copy"_a = true, "n_threads"_a = 4, simcoon_docs::Log_strain);
    m.def("finite_L", &finite_L, "F0"_a, "F1"_a, "DTime"_a, "copy"_a = true, simcoon_docs::finite_L);
    m.def("finite_D", &finite_D, "F0"_a, "F1"_a, "DTime"_a, "copy"_a = true, simcoon_docs::finite_D);
    m.def("finite_W", &finite_W, "F0"_a, "F1"_a, "DTime"_a, "copy"_a = true, simcoon_docs::finite_W);
    m.def("finite_Omega", &finite_Omega, "F0"_a, "F1"_a, "DTime"_a, "copy"_a = true, simcoon_docs::finite_Omega);
    m.def("finite_DQ", &finite_DQ, "Omega0"_a, "Omega1"_a, "DTime"_a, "copy"_a = true, simcoon_docs::finite_DQ);

    // register the objective rates library
    m.def("logarithmic", &logarithmic, "F0"_a, "F1"_a, "DTime"_a, "copy"_a = true, "This function computes the logarithmic strain velocity and the logarithmic spin, along with the correct rotation increment");
    m.def("logarithmic_R", &logarithmic_R, "F0"_a, "F1"_a, "DTime"_a, "copy"_a = true, "This function computes the logarithmic strain velocity and the Green-Naghdi spin, along with the correct rotation increment");
    m.def("A_R", &A_R, "F"_a, "copy"_a = true, "Log-strain concentration tensor A^R (rotated / log_R), 6x6 Voigt (De = A^R:D)");
    m.def("A_F", &A_F, "F"_a, "copy"_a = true, "Log-strain concentration tensor A^F (convected / log_F), 6x6 Voigt (De = A^F:D)");
    m.def("Delta_log_strain", &Delta_log_strain, "D"_a, "Omega"_a, "DTime"_a, "copy"_a = true, "This function computes the gradient of displacement (Eulerian) from the deformation gradient tensor");
    m.def("objective_rate", &objective_rate, "corate_name"_a, "F0"_a, "F1"_a, "dtime"_a, "return_de"_a = false, "n_threads"_a = 4, "Rate of deformation D, frame increment DR and spin Omega of the named objective rate between F0 and F1 (DR is the increment DF of the transformation gradient and Omega the velocity gradient under truesdell and logarithmic_F). With return_de=True the strain increment of that rate comes first: it is the increment the solver integrates, and it accumulates to ln V under the logarithmic rates and to the Almansi strain under truesdell once the stored strain is transported with DR (rotation; lower-convected under truesdell; symmetrised similarity under logarithmic_F).");
    m.def("Lt_convert", &Lt_convert, "Lt"_a, "F"_a, "stress"_a, "converter_key"_a, "n_threads"_a = 4,
        R"pbdoc(
Convert a tangent modulus between its box, material and spatial forms.

Each key is the name of the simcoon function it calls. ``Dtau`` keys work on
the Kirchhoff measure (no :math:`J` factor), ``Dsigma`` keys on the Cauchy
measure (:math:`1/J`).

Parameters
----------
Lt : numpy.ndarray
    Tangent to convert, shape (6, 6) or (6, 6, N).
F : numpy.ndarray
    Transformation gradient, shape (3, 3) or (3, 3, N).
stress : numpy.ndarray
    Cauchy stress in Voigt notation, shape (6,) or (6, N), for every key (the
    Kirchhoff keys use :math:`\tau = J\sigma` internally). Ignored by the
    ``LieDD`` keys.
converter_key : str
    Kirchhoff tangent to :math:`dS/dE`: ``Dtau_LieDD_2_DSDE`` (Lie tangent),
    ``DtauDe_2_DSDE`` (logarithmic box, the tangent ``umat`` returns),
    ``DtauDe_JaumannDD_2_DSDE``, ``DtauDe_GreenNaghdiDD_2_DSDE``,
    ``DTDH_2_DSDE`` (total formulation).

    :math:`dS/dE` to a Kirchhoff spatial tangent, the reverse direction:
    ``DSDE_2_Dtau_LieDD``, ``DSDE_2_Dtau_JaumannDD``,
    ``DSDE_2_Dtau_GreenNaghdiDD``, ``DSDE_2_Dtau_logarithmicDD``.

    Cauchy tangent to :math:`dS/dE`: ``Dsigma_LieDD_2_DSDE``,
    ``DsigmaDe_2_DSDE``, ``DsigmaDe_JaumannDD_2_DSDE``,
    ``DsigmaDe_GreenNaghdiDD_2_DSDE``. Each is its ``Dtau`` counterpart applied
    to :math:`J\,L^t`.

    :math:`dS/dE` to a Cauchy spatial tangent: ``DSDE_2_Dsigma_LieDD``,
    ``DSDE_2_Dsigma_JaumannDD``, ``DSDE_2_Dsigma_GreenNaghdiDD``,
    ``DSDE_2_Dsigma_logarithmicDD``.

    Change of objective rate of a Cauchy Lie tangent:
    ``Dsigma_LieDD_Dsigma_JaumannDD``, ``Dsigma_LieDD_Dsigma_GreenNaghdiDD``,
    ``Dsigma_LieDD_Dsigma_logarithmicDD``.
n_threads : int, default=4
    Number of threads of the batch form.

Returns
-------
numpy.ndarray
    Converted tangent, same shape as ``Lt``.

Notes
-----
The tangent ``umat`` and ``umat_T`` return is a Kirchhoff one (the box
:math:`\partial\hat{\boldsymbol{\tau}}/\partial\mathbf{e}`): convert it with
the ``Dtau`` keys.

.. warning::

   Before simcoon 2.7 the keys ``Dsigma_LieDD_2_DSDE``, ``DsigmaDe_2_DSDE``,
   ``DsigmaDe_JaumannDD_2_DSDE`` and ``DsigmaDe_GreenNaghdiDD_2_DSDE`` applied
   the Kirchhoff relations (no :math:`J` factor) under their Cauchy names.
   Since 2.7 they convert a Cauchy tangent, and their result is :math:`J`
   times the former one. A code that passed them the tangent of ``umat`` must
   use ``Dtau_LieDD_2_DSDE``, ``DtauDe_2_DSDE``, ``DtauDe_JaumannDD_2_DSDE``
   and ``DtauDe_GreenNaghdiDD_2_DSDE``, which return the former result.
)pbdoc");

    // register the hyperelastic library
    m.def("isochoric_invariants", &isochoric_invariants, "input"_a, "J"_a = 0., "copy"_a = true, simcoon_docs::isochoric_invariants);
    m.def("isochoric_pstretch", &isochoric_pstretch, "input"_a, "input_tensor"_a = "V", "J"_a = 0., "copy"_a = true, simcoon_docs::isochoric_pstretch);
    m.def("tau_iso_hyper_invariants", &tau_iso_hyper_invariants, "dWdI_1_bar"_a, "dWdI_2_bar"_a, "input"_a, "J"_a = 0., "copy"_a = true, simcoon_docs::tau_iso_hyper_invariants);
    m.def("sigma_iso_hyper_invariants", &sigma_iso_hyper_invariants, "dWdI_1_bar"_a, "dWdI_2_bar"_a, "input"_a, "J"_a = 0., "copy"_a = true, simcoon_docs::sigma_iso_hyper_invariants);
    m.def("tau_vol_hyper", &tau_vol_hyper, "dUdJ"_a, "input"_a, "J"_a = 0., "copy"_a = true, simcoon_docs::tau_vol_hyper);
    m.def("sigma_vol_hyper", &sigma_vol_hyper, "dUdJ"_a, "input"_a, "J"_a = 0., "copy"_a = true, simcoon_docs::sigma_vol_hyper);

    // register the transfer library
    m.def("v2t_strain", &v2t_strain, "input"_a, "copy"_a = true, simcoon_docs::v2t_strain);
    m.def("t2v_strain", &t2v_strain, "input"_a, "copy"_a = true, simcoon_docs::t2v_strain);
    m.def("v2t_stress", &v2t_stress, "input"_a, "copy"_a = true, simcoon_docs::v2t_stress);
    m.def("t2v_stress", &t2v_stress, "input"_a, "copy"_a = true, simcoon_docs::t2v_stress); 

    // Register the from-python converters for eshelby
    m.def("Eshelby_sphere", &Eshelby_sphere, "nu"_a, "copy"_a = true, simcoon_docs::Eshelby_sphere);
    m.def("Eshelby_cylinder", &Eshelby_cylinder, "nu"_a, "copy"_a = true, simcoon_docs::Eshelby_cylinder);
    m.def("Eshelby_prolate", &Eshelby_prolate, "nu"_a, "aspect_ratio"_a, "copy"_a = true, simcoon_docs::Eshelby_prolate);
    m.def("Eshelby_oblate", &Eshelby_oblate, "nu"_a, "aspect_ratio"_a, "copy"_a = true, simcoon_docs::Eshelby_oblate);
    m.def("Eshelby_penny", &Eshelby_penny, "nu"_a, "copy"_a = true, simcoon_docs::Eshelby_penny);
    m.def("Eshelby", &Eshelby, "L"_a, "a1"_a = 1., "a2"_a = 1., "a3"_a = 1., "mp"_a = 50, "np"_a = 50, "copy"_a = true, simcoon_docs::Eshelby);
    m.def("T_II", &T_II, "L"_a, "a1"_a = 1., "a2"_a = 1., "a3"_a = 1., "mp"_a = 50, "np"_a = 50, "copy"_a = true, simcoon_docs::T_II);

    // Register tensor2 and tensor4 classes
    register_tensor(m);

    // Register the Rotation class
    register_rotation(m);

    // Register the from-python converters for lagrange
    m.def("lagrange_exp", &lagrange_exp, "This function is used to determine an exponential Lagrange Multiplier (like contact in Abaqus)");
    m.def("dlagrange_exp", &dlagrange_exp, "This function is used to determine the first derivative of an exponential Lagrange Multiplier");
    m.def("lagrange_pow_0", &lagrange_pow_0, "This function is used to determine a power-law Lagrange Multiplier for problem such x >= 0");
    m.def("dlagrange_pow_0", &dlagrange_pow_0, "This function is used to determine the first derivative of a power-law Lagrange Multiplier for problem such x >= 0");
    m.def("lagrange_pow_1", &lagrange_pow_1, "This function is used to determine a power-law Lagrange Multiplier for problem such x <= 1");
    m.def("dlagrange_pow_1", &dlagrange_pow_1, "This function is used to determine the first derivative of a power-law Lagrange Multiplier for problem such x <= 1");
    m.def("d2lagrange_pow_1", &d2lagrange_pow_1, "This function is used to determine the SECOND derivative of a power-law Lagrange Multiplier for problem such x <= 1");

    // Register the from-python converters for stress
    m.def("stress_convert", &stress_convert, "sigma"_a, "F"_a, "converter_key"_a, "J"_a = 0., "copy"_a = true, simcoon_docs::stress_convert);

    // umat
    // NOTE (single/direct callers): kernels may request a step cut instead of
    // integrating a too-large increment (e.g. the modular engine rejects a
    // non-finite or runaway return-mapping result and leaves statev untouched
    // with an elastic Lt). The simcoon solver honors this via tnew_dt < 1 and
    // retries with a smaller increment; couplers driving umat directly must
    // subdivide the increment themselves in that situation.
    // corate: the objective rate the returned Lt is expressed in (see corate_kinematics;
    // 0 Jaumann, 1 Green-Naghdi, 2 XBM/log, 3 log_R, 4 Truesdell, 5 log_F). Default 3 = log_R,
    // the framework's route. The small-strain/in-rate kernels ignore it, since
    // their tangent is already in the solver's frame.
    m.def("umat_sizes", &umat_sizes, "umat_name"_a, "props"_a = pybind11::none(), "thermomechanical"_a = false,
          R"pbdoc(
Minimal number of props and state variables of a law.

Parameters
----------
umat_name : str
    Name of the law (see the UMAT catalogue).
props : array_like, optional
    Props of the law. Needed by the laws whose sizes depend on them: the
    number of branches of PRONK and ZENNK, of terms of OGDEN and SWANH, of
    fibre families of HOLZA, of surfaces of EPHIN and EPCHG, of variants of
    SMAMO and SMAMC, and the state variables of the names served by the
    modular engine (MODUL and the legacy names it serves).
thermomechanical : bool, default=False
    Sizes of the thermomechanical face (``sim.umat_T``), whose props carry
    the thermal values in front: ``rho, c_p``, or ``rho, c_p^A, c_p^M`` for
    the unified SMA laws.

Returns
-------
dict
    ``{"nprops": int or None, "nstatev": int or None}``. ``None`` marks a size
    the library cannot tell: it depends on ``props`` that were not given or
    are too short, or it belongs to the law itself (UMEXT, UMABA, UMANS,
    PYEXT, the mean-field schemes, the props of MODUL). With props too short
    to read a count from, ``nprops`` is what reading that count takes.

Raises
------
ValueError
    For a name the library does not serve, or without that face.

Examples
--------
>>> import simcoon as sim
>>> sim.umat_sizes("EPICP", [70000., 0.3, 0., 300., 500., 0.3])
{'nprops': 6, 'nstatev': 8}
>>> sim.umat_sizes("SMADI", thermomechanical=True)
{'nprops': 31, 'nstatev': 17}
)pbdoc");
    m.def("umat", &launch_umat, "umat_name"_a, "etot"_a, "Detot"_a, "F0"_a, "F1"_a, "sigma"_a, "DR"_a, "props"_a, "statev"_a, "time"_a, "dtime"_a, "Wm"_a, "temp"_a = pybind11::none(), "ndi"_a = 3, "nshr"_a = pybind11::none(), "n_threads"_a = 4, "tangent_mode"_a = simcoon::tangent_default, "corate"_a = pybind11::none(), "work_correction"_a = true, "tangent_output"_a = "box", "start"_a = pybind11::none(), "kinematic_form"_a = pybind11::none(), "DT"_a = pybind11::none(), "condense"_a = "spatial_face", "ncp"_a = "fischer_burmeister", "integrator"_a = "default", simcoon_docs::umat);
    m.def("umat_T", &launch_umat_T, "umat_name"_a, "etot"_a, "Detot"_a, "sigma"_a, "DR"_a, "props"_a, "statev"_a, "time"_a, "dtime"_a, "Wm"_a, "Wt"_a, "T"_a, "DT"_a, "ndi"_a = 3, "nshr"_a = pybind11::none(), "n_threads"_a = 4, "tangent_mode"_a = simcoon::tangent_default, "start"_a = pybind11::none(), "F0"_a = pybind11::none(), "F1"_a = pybind11::none(), "kinematic_form"_a = pybind11::none(), "condense"_a = "spatial_face", "tangent_output"_a = "box", "integrator"_a = "default", "ncp"_a = "fischer_burmeister", simcoon_docs::umat_T);

    m.def("umat_start_warnings", &umat_start_warnings, "umat_name"_a, "props"_a, "thermomechanical"_a = false, simcoon_docs::umat_start_warnings);

    // Register the from-python converters for read and solver
    // tangent_mode named constants (see parameter.hpp): 0 = none/explicit,
    // 1 = continuum, 2 = algorithmic (default), 3 = closest-point
    m.attr("tangent_none") = simcoon::tangent_none;
    m.attr("tangent_continuum") = simcoon::tangent_continuum;
    m.attr("tangent_algorithmic") = simcoon::tangent_algorithmic;
    m.attr("tangent_closest_point") = simcoon::tangent_closest_point;
    m.attr("tangent_default") = simcoon::tangent_default;
    m.attr("integrator_cutting_plane") = simcoon::integrator_cutting_plane;
    m.attr("integrator_closest_point") = simcoon::integrator_closest_point;
    m.attr("integrator_default") = simcoon::integrator_default;
    m.attr("corate_type_total") = simcoon::corate_type_total;
    m.def("total_formulation_serves", &simcoon::total_formulation_serves, "umat_name"_a, "Whether the named law can run under kinematic_form='total' (ln U and its dual stress T): the log-strain box laws, MODUL among them, and the hyperelastic laws built on F; not HYPOO nor a law whose stress is not the Kirchhoff stress.");
    m.def("condensation_serves", &condensation_serves, "umat_name"_a, "ndi"_a, "nshr"_a = pybind11::none(), "kinematic_form"_a = pybind11::none(), "Whether sim.umat(umat_name, ..., ndi=ndi, nshr=nshr, kinematic_form=kinematic_form) serves the condensed state, under condense='spatial_face' or 'material_face' alike: the law runs 3D, the stress the condition is written on vanishes at convergence on the stress-free components, and the tangent is the Schur complement of the law's own, exact whenever that one is. Under condense='spatial_face' that stress is the law's own (tau_hat under the rate form, T under the total one): it coincides with the traction-free condition only when the free directions are principal, otherwise the second Piola-Kirchhoff S_C is of second order in the shears coupling kept and free directions (first order for anisotropy axes tilted out of the free planes); condense='material_face' sets S_C = 0. True for ndi = 3 (nothing condensed); False for a law not validated in that form, an invalid (ndi, nshr), or an objective rate other than log_R. Raises ValueError on an unknown kinematic_form.");

    //The file-driven entry points (solver, read_matprops, read_path) are gone: the loading
    //programme is built in Python and handed over in memory. See simcoon.solver.solve.
    m.def("solver_run", &solver_run, "blocks"_a, "T_init"_a, "umat_name"_a, "props"_a, "nstatev"_a, "orientation"_a = pybind11::none(), "solver_type"_a = 0, "corate_type"_a = 3, "params"_a = pybind11::dict(), "record_tangent"_a = true, "phases"_a = pybind11::none(), "In-memory solver: blocks as Block.to_dict() makes them, `orientation` a {psi, theta, phi} dict in degrees, `phases` the sub-phase dicts of a mean-field model; returns the raw history as a dict of arrays. simcoon.solver.solve is the public entry");


}
