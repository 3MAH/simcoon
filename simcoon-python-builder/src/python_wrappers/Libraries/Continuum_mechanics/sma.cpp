#include <string>
#include <simcoon/python_wrappers/numpy_to_arma.hpp>
#include <armadillo>

#include <simcoon/Continuum_mechanics/Functions/sma.hpp>
#include <simcoon/python_wrappers/Libraries/Continuum_mechanics/sma.hpp>

using namespace std;
using namespace arma;
namespace py=pybind11;

namespace simpy {

py::dict sma_dissipation_limit(const std::string &umat_name, const py::array_t<double> &props, const bool &thermomechanical) {
    const vec props_cpp = simpy::numpy_to_arma::arr_to_col(props);
    const simcoon::SMADissipationLimit lim = simcoon::sma_dissipation_limit(umat_name, props_cpp, thermomechanical);
    py::dict d;
    d["D"] = lim.D;
    d["Y0t"] = lim.Y0t;
    d["sigma_limit"] = lim.sigma_limit;
    return d;
}

} //namespace simpy
