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

///@file umat_registry.cpp
///@brief The table of the constitutive law names
///@version 1.0

#include <map>
#include <string>
#include <vector>
#include <simcoon/Continuum_mechanics/Functions/tensor.hpp>
#include <simcoon/Continuum_mechanics/Umat/umat_registry.hpp>

namespace simcoon{

namespace {

using K = UmatKernel;
using C = CondensedForms;
using T = Tensor2Type;
using SM = StressMeasure;
using R = UmatSizeRule;

// props and statev counts of the mechanical layout (statev: the dedicated kernels of the name)
constexpr umat_size fixed(int nprops, int nstatev = -1) { return {R::declared, nprops, nstatev}; }

// N items counted at props(count_at), each adding props (and statev) to the fixed counts
constexpr umat_size counted(int nprops, int nstatev, int count_at, int props_per_item, int statev_per_item = 0)
{
    return {R::declared, nprops, nstatev, count_at, props_per_item, statev_per_item};
}

// unified SMA laws: the thermomechanical props carry rho, c_p^A, c_p^M in front
constexpr umat_size sma(int nprops, int nstatev) { return {R::declared, nprops, nstatev, -1, 0, 0, 3}; }

constexpr umat_size special(UmatSizeRule rule, int nprops = -1) { return {rule, nprops}; }

// a log-strain box with its tensorial statev declared (empty: no tensorial state)
umat_convention box(std::vector<StatevTensor> statev_tensors = {})
{
    return {SM::kirchhoff, true, true, std::move(statev_tensors), false};
}

// a log-strain box whose statev layout is not declared: refused under corates 4 and 5
umat_convention box_undeclared()
{
    return {SM::kirchhoff, true, false, {}, false};
}

// a kernel built on F: objective in the lab frame, native material tangent dS/dE
umat_convention on_F()
{
    return {SM::kirchhoff, false, false, {}, true};
}

// a log-strain box answering in a host code's conventions (Cauchy stress; the finite dispatch converts
// its stress and tangent), statev layout undeclared
umat_convention host_box()
{
    return {SM::cauchy, true, false, {}, false};
}

}  // namespace

// plain types only: no arma static (destructor at DLL unload, Windows)
const std::map<std::string, umat_entry> &umat_registry()
{
    static const std::map<std::string, umat_entry> registry = {
        // name            mechanical            finite                thermomechanical, sizes  finite convention                     condensed          L_eff
        // --- external plugins: the small-strain route, and the finite route as log-strain boxes in the
        //     material frame (UMEXT in the simcoon convention, as PYEXT; the host plugins in their own:
        //     Cauchy, a Jaumann (Abaqus) or Green-Naghdi (Ansys) tangent converted by the dispatch) ---
        {"UMEXT",       {K::plugin_ext,        K::plugin_ext,         K::none, {},                 box_undeclared()}},
        {"UMABA",       {K::plugin_abaqus,     K::plugin_abaqus,      K::none, {},                 host_box()}},
        {"UMANS",       {K::plugin_ansys,      K::plugin_ansys,       K::none, {},                 host_box()}},
        // --- linear elasticity: the modular adapter on the mechanical faces, dedicated thermomechanical kernels ---
        {"ELISO",       {K::legacy_modular,    K::legacy_modular,     K::elasticity_iso, fixed(3, 1),       box(),                              C::rate_and_total, K::elasticity_iso}},
        {"ELIST",       {K::legacy_modular,    K::legacy_modular,     K::elasticity_trans_iso, fixed(8, 1), box(),                              C::rate_and_total, K::elasticity_trans_iso}},
        {"ELORT",       {K::legacy_modular,    K::legacy_modular,     K::elasticity_ortho, fixed(12, 1),     box(),                              C::rate_and_total, K::elasticity_ortho}},
        // --- plasticity: the modular adapter; the dedicated kernels under _closed ---
        {"EPICP",       {K::legacy_modular,    K::legacy_modular,     K::legacy_modular, fixed(6),       box({{2, T::strain}}),              C::rate_and_total}},   // [T_init, p, EP]
        {"EPICP_closed",{K::plasticity_iso,    K::plasticity_iso,     K::plasticity_iso, fixed(6, 8),       box({{2, T::strain}})}},
        {"EPKCP",       {K::legacy_modular,    K::legacy_modular,     K::legacy_modular, fixed(7),       box_undeclared(),                   C::rate_and_total}},
        {"EPKCP_closed",{K::none,              K::none,               K::plasticity_kin_iso, fixed(7, 14)}},
        {"EPCHA",       {K::legacy_modular,    K::legacy_modular,     K::none, fixed(10),                 box({{2, T::strain},                // EP
                                                                                                   {8, T::strain},                // a_1 (no stored back stress)
                                                                                                   {14, T::strain}}),             // a_2
                                                                                                                                  C::rate_and_total}},
        {"EPCHA_closed",{K::plasticity_chaboche, K::plasticity_chaboche, K::none, fixed(10, 33),              box({{2, T::strain},                // EP
                                                                                                   {8, T::strain},                // a_1
                                                                                                   {14, T::strain},               // a_2
                                                                                                   {20, T::stress},               // X_1
                                                                                                   {26, T::stress}})}},           // X_2
        {"EPJCK",       {K::legacy_modular,    K::legacy_modular,     K::johnson_cook, fixed(11, 9),         box({{2, T::strain}}),              C::rate_and_total}},   // [T_init, p, EP, pdot]; thermomechanical face: the dedicated kernel
        {"EPJCK_closed",{K::johnson_cook,      K::johnson_cook,       K::johnson_cook, fixed(11, 9),         box({{2, T::strain}}),              C::rate_and_total}},
        {"EPHIL",       {K::legacy_modular,    K::legacy_modular,     K::none, fixed(12),                 box_undeclared(),                   C::rate_and_total}},
        {"EPTRI",       {K::legacy_modular,    K::legacy_modular,     K::none, fixed(12),                 box_undeclared()}},
        {"EPHAC",       {K::legacy_modular,    K::legacy_modular,     K::none, fixed(17),                 box_undeclared()}},
        {"EPANI",       {K::legacy_modular,    K::legacy_modular,     K::none, fixed(20),                 box_undeclared()}},
        {"EPDFA",       {K::legacy_modular,    K::legacy_modular,     K::none, fixed(18),                 box_undeclared()}},
        {"EPCHG",       {K::legacy_modular,    K::legacy_modular,     K::none, special(R::epchg),                 box_undeclared()}},
        {"EPHIN",       {K::legacy_modular,    K::legacy_modular,     K::none, counted(4, -1, 3, 9),                 box_undeclared()}},
        // --- shape memory alloys and damage: small-strain route ---
        {"SMADI",       {K::sma_unified,       K::none,               K::sma_unified, sma(28, 17),          {},                                 C::rate}},
        {"SMADC",       {K::sma_unified,       K::none,               K::sma_unified, sma(30, 17)}},
        {"SMAAI",       {K::sma_unified,       K::none,               K::sma_unified, sma(35, 17)}},
        {"SMAAC",       {K::sma_unified,       K::none,               K::sma_unified, sma(37, 17)}},
        {"SMRDI",       {K::sma_unified_R,     K::none,               K::sma_unified_R, sma(35, 30)}},
        {"SMRDC",       {K::sma_unified_R,     K::none,               K::sma_unified_R, sma(37, 30)}},
        {"SMRAI",       {K::sma_unified_R,     K::none,               K::sma_unified_R, sma(42, 30)}},
        {"SMRAC",       {K::sma_unified_R,     K::none,               K::sma_unified_R, sma(44, 30)}},
        {"SMAMO",       {K::sma_mono,          K::none,               K::none, special(R::sma_mono, 2)}},
        {"SMAMC",       {K::sma_mono,          K::none,               K::none, special(R::sma_mono, 3)}},
        {"LLDM0",       {K::damage_LLD0,       K::none,               K::none, fixed(18, 10)}},
        // --- viscoelasticity ---
        {"ZENER",       {K::legacy_modular,    K::legacy_modular,     K::legacy_modular, fixed(7),       box_undeclared(),                   C::rate}},   // one Maxwell branch by parameter map
        {"ZENER_closed",{K::zener,             K::none,               K::zener, fixed(7, 8)}},
        {"ZENNK",       {K::zener_N,           K::none,               K::zener_N, counted(4, 7, 3, 4, 7),              {},                                 C::rate}},
        {"PRONK",       {K::legacy_modular,    K::legacy_modular,     K::legacy_modular, counted(4, -1, 3, 4),       box_undeclared(),                   C::rate}},   // one block per branch: no declared layout
        {"PRONK_closed",{K::prony_N,           K::none,               K::prony_N, counted(4, 7, 3, 4, 7)}},
        // --- finite-strain kernels ---
        {"HYPOO",       {K::none,              K::hypoelasticity_ortho, K::none, fixed(12, 1),               box()}},   // the rate counterpart of ELORT, tau_{n+1} = tau_n + L : DEel
        {"SNTVE",       {K::none,              K::saint_venant,       K::none, fixed(3, 1),                 on_F(),                             C::rate_and_total}},
        // --- hyperelasticity in the isochoric invariants: the modular HYPER_INVARIANTS block (corate 3 and the
        //     total formulation only, as MODUL); the kernels built on F keep NEOHC_closed and NEOHI_closed ---
        {"NEOHI",       {K::none,              K::legacy_modular,     K::none, fixed(3),                 box(),                              C::rate_and_total}},   // [T_init]; NEOHC potential, quadratic U(J)
        {"NEOHI_closed",{K::none,              K::neo_hookean_incomp, K::none, fixed(3, 1),                 on_F(),                             C::rate_and_total}},
        {"NEOHC",       {K::none,              K::legacy_modular,     K::none, fixed(2),                 box(),                              C::rate_and_total}},   // [T_init]
        {"NEOHC_closed",{K::none,              K::hyper_invariants,   K::none, fixed(2, 1),                 on_F(),                             C::rate_and_total}},
        {"MOORI",       {K::none,              K::legacy_modular,     K::none, fixed(3),                 box(),                              C::rate_and_total}},
        {"YEOHH",       {K::none,              K::legacy_modular,     K::none, fixed(4),                 box(),                              C::rate_and_total}},
        {"ISHAH",       {K::none,              K::legacy_modular,     K::none, fixed(4),                 box()}},
        {"GETHH",       {K::none,              K::legacy_modular,     K::none, fixed(3),                 box()}},
        {"SWANH",       {K::none,              K::legacy_modular,     K::none, counted(2, -1, 0, 4),                 box()}},
        {"HOLZA",       {K::none,              K::legacy_modular,     K::none, counted(6, -1, 4, 3),                 box()}},   // fibre directions in the material frame
        {"OGDEN",       {K::none,              K::hyper_pstretch,     K::none, counted(2, 1, 0, 2),                 on_F()}},
        // --- the modular engine: a Hencky hyperelastic composition under finite strain (corate 3 or the total form) ---
        {"MODUL",       {K::modular,           K::modular,            K::modular, special(R::modular_stream),              box_undeclared(),                   C::rate_and_total}},
        // --- a Python law through the registered callback: fed the log strain, returns tau ---
        {"PYEXT",       {K::python_callback,   K::python_callback,    K::none, {},                 box_undeclared()}},
        // --- mean-field schemes over sub-phases ---
        {"MIHEN",       {K::mean_field_homogeneous,     K::none,      K::none, {},                 {},                                 C::none,           K::mean_field_homogeneous}},
        {"MIMTN",       {K::mean_field_mori_tanaka,     K::none,      K::none, {},                 {},                                 C::none,           K::mean_field_mori_tanaka}},
        {"MISCN",       {K::mean_field_self_consistent, K::none,      K::none, {},                 {},                                 C::none,           K::mean_field_self_consistent}},
        {"MIPLN",       {K::mean_field_periodic_layer,  K::none,      K::none, {},                 {},                                 C::none,           K::mean_field_periodic_layer}},
    };
    return registry;
}

const umat_entry *umat_entry_of(const std::string &umat_name)
{
    const auto &registry = umat_registry();
    const auto it = registry.find(umat_name);
    return (it != registry.end()) ? &it->second : nullptr;
}

int mean_field_scheme(const UmatKernel &kernel)
{
    switch (kernel) {
        case K::mean_field_homogeneous: return 100;
        case K::mean_field_mori_tanaka: return 101;
        case K::mean_field_self_consistent: return 103;
        case K::mean_field_periodic_layer: return 104;
        default: return 0;
    }
}

bool kernel_reads_ncp(const UmatKernel &kernel, const bool &thermomechanical)
{
    switch (kernel) {
        case K::modular: case K::legacy_modular: return true;
        case K::plasticity_iso: return !thermomechanical;
        case K::sma_unified: case K::sma_unified_R: return true;
        default: return false;
    }
}

bool kernel_serves_closest_point(const UmatKernel &kernel, const bool &thermomechanical)
{
    switch (kernel) {
        case K::modular: case K::legacy_modular: case K::plasticity_iso: return true;
        case K::plasticity_kin_iso: return thermomechanical;
        case K::sma_unified: case K::sma_unified_R: return true;
        case K::plasticity_chaboche: case K::johnson_cook: return !thermomechanical;
        default: return false;
    }
}

bool kernel_defaults_closest_point(const UmatKernel &kernel)
{
    return kernel == K::sma_unified || kernel == K::sma_unified_R;
}

} //namespace simcoon
