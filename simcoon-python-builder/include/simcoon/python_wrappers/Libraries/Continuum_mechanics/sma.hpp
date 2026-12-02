#pragma once
#include <string>
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

namespace simpy{

//D, Y0t and the admissible Mises stress of a unified SMA law (SMA*, SMR*) from its props
pybind11::dict sma_dissipation_limit(const std::string &umat_name, const pybind11::array_t<double> &props, const bool &thermomechanical = false);

} //namespace simpy
