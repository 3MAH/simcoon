"""Sizes of the laws: sim.umat_sizes gives the minimal number of props and state variables of each
name of the registry, and a start call with fewer props is refused by name with the count needed,
on the mechanical, finite and thermomechanical faces and in the solver."""
import numpy as np
import pytest

import simcoon as sim
from simcoon.solver import StepMeca, solve

C40, S40 = np.cos(np.deg2rad(40.0)), np.sin(np.deg2rad(40.0))
SMA = [0, 70000.0, 70000.0, 0.3, 0.3, 1e-6, 1e-6, 0.0, 0.05, 0.021, 0.0, 6.0, 5.0,
       293.15, 273.15, 313.15, 333.15, 0.2, 0.2, 0.2, 0.2, 300.0, 1.4, 2.0, 1e-6, 1e-3, 1.0, 1e8]
SMA_C = SMA[:5] + [27000.0, 27000.0] + SMA[5:]   # cubic elasticity: G_A, G_M after the Poisson ratios
DFA = [0.5, 0.5, 0.5, 1.5, 1.5, 1.5, 0.0]
REO = [200.0, 5000.0, 0.05, 1e-6, 1e-3, 1.0, 1e8]
CHABOCHE = [210000.0, 0.3, 85000.0, 0.0, 300.0, 200.0, 20.0, 30000.0, 172.0, 19500.0, 301.0]
BRANCH = [1500.0, 0.35, 3000.0, 1200.0]
# one variant (n, m: 6 values) and its 1x1 interaction matrix after the 14 common parameters
MONO = [0.0, 0.1, 0.2, 280.0, 300.0, 1.0, 1e-6, 1e-3, 1.0, 1e8, 1e-6, 1e-3, 1.0, 1e8,
        1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0]

# name: (mechanical props, nprops, nstatev, "small" | "finite" route of sim.umat, thermomechanical face)
LAWS = {
    "ELISO": ([70000.0, 0.3, 1e-5], 3, 1, "small", True),
    "ELIST": ([3, 230000.0, 15000.0, 0.02, 0.4, 50000.0, 0.0, 0.0], 8, 1, "small", True),
    "ELORT": ([150000.0, 9000.0, 8000.0, 0.3, 0.25, 0.4, 5000.0, 4500.0, 3000.0, 0.0, 0.0, 0.0], 12, 1, "small", True),
    "EPICP": ([70000.0, 0.3, 0.0, 200.0, 1000.0, 1.0], 6, 8, "small", True),
    "EPICP_closed": ([70000.0, 0.3, 0.0, 200.0, 1000.0, 1.0], 6, 8, "small", True),
    "EPKCP": ([70000.0, 0.3, 0.0, 200.0, 1000.0, 1.0, 20000.0], 7, 14, "small", True),
    "EPKCP_closed": ([70000.0, 0.3, 0.0, 200.0, 1000.0, 1.0, 20000.0], 7, 14, None, True),
    "EPCHA": ([210000.0, 0.3, 0.0, 300.0, 200.0, 20.0, 30000.0, 172.0, 19500.0, 301.0], 10, 20, "small", False),
    "EPCHA_closed": ([210000.0, 0.3, 0.0, 300.0, 200.0, 20.0, 30000.0, 172.0, 19500.0, 301.0], 10, 33, "small", False),
    "EPJCK": ([200000.0, 0.33, 0.0, 792.0, 510.0, 0.26, 0.014, 1.0, 1.03, 293.0, 1793.0], 11, 9, "small", True),
    "EPJCK_closed": ([200000.0, 0.33, 0.0, 792.0, 510.0, 0.26, 0.014, 1.0, 1.03, 293.0, 1793.0], 11, 9, "small", True),
    "EPHIL": ([70000.0, 0.3, 0.0, 200.0, 1000.0, 1.0, 0.5, 0.6, 0.7, 1.5, 1.5, 1.5], 12, 8, "small", False),
    "EPTRI": ([70000.0, 0.3, 0.0, 200.0, 1000.0, 1.0, 0.5, 0.6, 0.7, 1.5, 1.5, 1.5], 12, 8, "small", False),
    "EPHAC": (CHABOCHE + [0.5, 0.5, 0.5, 3.0, 3.0, 3.0], 17, 20, "small", False),
    "EPANI": (CHABOCHE + [1.0, 1.0, 1.0, -0.5, -0.5, -0.5, 1.5, 1.5, 1.5], 20, 20, "small", False),
    "EPDFA": (CHABOCHE + [0.5, 0.5, 0.5, 1.5, 1.5, 1.5, 0.0], 18, 20, "small", False),
    "EPCHG": ([140000.0, 0.3, 230000.0, 1e-6, 620.0, 2.0, 2.0, 0.0, 2000.0, 7.8, 2000.0, 0.79,
               30382.0, 172.0, 195142.0, 3012.0], 16, 20, "small", False),
    "EPHIN": ([70000.0, 0.3, 0.0, 1.0, 200.0, 1000.0, 1.0, 0.5, 0.6, 0.7, 1.5, 1.5, 1.5], 13, 8, "small", False),
    "SMADI": (SMA, 28, 17, "small", True),
    "SMADC": (SMA_C, 30, 17, "small", True),
    "SMAAI": (SMA + DFA, 35, 17, "small", True),
    "SMAAC": (SMA_C + DFA, 37, 17, "small", True),
    "SMRDI": (SMA + REO, 35, 30, "small", True),
    "SMRDC": (SMA_C + REO, 37, 30, "small", True),
    "SMRAI": (SMA + DFA + REO, 42, 30, "small", True),
    "SMRAC": (SMA_C + DFA + REO, 44, 30, "small", True),
    "SMAMO": ([70000.0, 0.3] + MONO, 23, 9, "small", False),
    "SMAMC": ([130000.0, 90000.0, 30000.0] + MONO, 24, 9, "small", False),
    "LLDM0": ([1, 138000.0, 11000.0, 0.0223, 0.40, 5500.0, -0.3e-6, 30e-6,
               0.10, 0.30, 0.15, 0.40, 1.20, 2.5, 2.0, 50.0, 0.5, 300.0], 18, 10, "small", False),
    "ZENER": ([3000.0, 0.35, 0.0] + BRANCH, 7, 8, "small", True),
    "ZENER_closed": ([3000.0, 0.35, 0.0] + BRANCH, 7, 8, "small", True),
    "ZENNK": ([3000.0, 0.35, 0.0, 2.0] + 2 * BRANCH, 12, 21, "small", True),
    "PRONK": ([3000.0, 0.35, 0.0, 2.0] + 2 * BRANCH, 12, 15, "small", True),
    "PRONK_closed": ([3000.0, 0.35, 0.0, 2.0] + 2 * BRANCH, 12, 21, "small", True),
    "HYPOO": ([150000.0, 9000.0, 8000.0, 0.3, 0.25, 0.4, 5000.0, 4500.0, 3000.0, 0.0, 0.0, 0.0], 12, 1, "finite", False),
    "SNTVE": ([100000.0, 0.3, 0.0], 3, 1, "finite", False),
    "NEOHI": ([2000.0, 0.40, 0.0], 3, 1, "finite", False),
    "NEOHI_closed": ([2000.0, 0.40, 0.0], 3, 1, "finite", False),
    "NEOHC": ([1000.0, 10000.0], 2, 1, "finite", False),
    "NEOHC_closed": ([1000.0, 10000.0], 2, 1, "finite", False),
    "MOORI": ([0.3, 0.05, 1000.0], 3, 1, "finite", False),
    "YEOHH": ([0.30, -0.010, 0.0005, 1000.0], 4, 1, "finite", False),
    "ISHAH": ([0.3, 0.01, 0.05, 1000.0], 4, 1, "finite", False),
    "GETHH": ([0.3, 0.05, 1000.0], 3, 1, "finite", False),
    "SWANH": ([2.0, 4000.0, 0.5, 0.1, 0.9, 0.6, 0.2, 0.05, 1.1, 0.8], 10, 1, "finite", False),
    "HOLZA": ([0.0354, 0.0107, 7.48, 0.1, 2.0, C40, S40, 0.0, C40, -S40, 0.0, 1000.0], 12, 1, "finite", False),
    "OGDEN": ([2.0, 1000.0, 0.4, 1.3, 0.1673, 4.0], 6, 1, "finite", False),
}
# sizes the library does not hold: plugins, the Python law, the mean-field schemes
UNDECLARED = ["UMEXT", "UMABA", "UMANS", "PYEXT", "MIHEN", "MIMTN", "MISCN", "MIPLN"]
# the laws whose sizes need props: without them nothing is known
COUNTED = ["EPCHG", "EPHIN", "SMAMO", "SMAMC", "ZENNK", "PRONK", "PRONK_closed", "SWANH", "HOLZA", "OGDEN"]
THERMAL = {name: ([1e-9, 500.0, 500.0] if name.startswith(("SMA", "SMR")) else [1e-9, 500.0])
           for name, case in LAWS.items() if case[4]}

col = lambda a: np.asfortranarray(np.asarray(a, dtype=float).reshape(-1, 1))
I3 = np.asfortranarray(np.eye(3)[:, :, None])


def start_call(name, props, nstatev, route):
    F = I3 if route == "finite" else np.empty(0)
    return sim.umat(name, col(np.zeros(6)), col(np.zeros(6)), F, F, col(np.zeros(6)), I3, col(props),
                    col(np.zeros(nstatev)), 0.0, 1.0, col(np.zeros(4)), temp=np.array([293.15]), start=True)


def start_call_T(name, props, nstatev):
    return sim.umat_T(name, col(np.zeros(6)), col(np.zeros(6)), col(np.zeros(6)), I3, col(props),
                      col(np.zeros(nstatev)), 0.0, 1.0, col(np.zeros(4)), col(np.zeros(3)),
                      np.array([293.15]), np.zeros(1), start=True)


@pytest.mark.parametrize("name", list(LAWS))
def test_sizes_of_the_mechanical_face(name):
    props, nprops, nstatev, route, _ = LAWS[name]
    assert len(props) == nprops
    if route is None:   # a thermomechanical kernel only
        with pytest.raises(ValueError, match="no mechanical face"):
            sim.umat_sizes(name, props)
        return
    assert sim.umat_sizes(name, props) == {"nprops": nprops, "nstatev": nstatev}
    out = start_call(name, props, nstatev, route)
    assert np.isfinite(out[0]).all()
    with pytest.raises(ValueError, match=rf"{name}: props holds {nprops - 1} values, at least {nprops} are needed"):
        start_call(name, props[:-1], nstatev, route)


@pytest.mark.parametrize("name", list(THERMAL))
def test_sizes_of_the_thermomechanical_face(name):
    props, nprops, nstatev = THERMAL[name] + LAWS[name][0], len(THERMAL[name]) + LAWS[name][1], LAWS[name][2]
    assert sim.umat_sizes(name, props, thermomechanical=True) == {"nprops": nprops, "nstatev": nstatev}
    out = start_call_T(name, props, nstatev)
    assert np.isfinite(out[0]).all()
    with pytest.raises(ValueError, match=rf"{name} \(thermomechanical\): props holds {nprops - 1} values, "
                                         rf"at least {nprops} are needed"):
        start_call_T(name, props[:-1], nstatev)


@pytest.mark.parametrize("name", [n for n in LAWS if n not in COUNTED and LAWS[n][3] is not None])
def test_fixed_props_count_needs_no_props(name):
    assert sim.umat_sizes(name)["nprops"] == LAWS[name][1]


@pytest.mark.parametrize("name", COUNTED)
def test_counted_laws_need_their_props(name):
    props = LAWS[name][0]
    assert sim.umat_sizes(name) == {"nprops": None, "nstatev": None}
    head = sim.umat_sizes(name, props[:1])   # at most the count is read: a lower bound
    assert 1 < head["nprops"] <= len(props)


def test_repeated_items_follow_the_count():
    one = [3000.0, 0.35, 0.0, 1.0] + BRANCH
    assert sim.umat_sizes("ZENNK", one) == {"nprops": 8, "nstatev": 14}
    assert sim.umat_sizes("PRONK", one) == {"nprops": 8, "nstatev": 8}
    assert sim.umat_sizes("ZENNK", [1e-9, 500.0] + one, thermomechanical=True) == {"nprops": 10, "nstatev": 14}
    three = [3000.0, 0.35, 0.0, 3.0] + BRANCH   # three branches declared, one given
    assert sim.umat_sizes("ZENNK", three)["nprops"] == 16
    with pytest.raises(ValueError, match="at least 16 are needed for the 3 repeated items"):
        start_call("ZENNK", three, 28, "small")


@pytest.mark.parametrize("name", UNDECLARED)
def test_sizes_the_library_does_not_hold(name):
    assert sim.umat_sizes(name) == {"nprops": None, "nstatev": None}


def test_modular_stream_counts_its_statev():
    from simcoon.modular import IsotropicElasticity, LinearIsotropicHardening, ModularMaterial, Plasticity
    mat = ModularMaterial(elasticity=IsotropicElasticity(C1=70000.0, C2=0.3),
                          mechanisms=[Plasticity(sigma_Y=200.0, isotropic_hardening=LinearIsotropicHardening(H=1000.0))])
    assert sim.umat_sizes("MODUL") == {"nprops": None, "nstatev": None}
    assert sim.umat_sizes("MODUL", list(mat.props)) == {"nprops": None, "nstatev": mat.nstatev}


def test_every_name_of_the_catalogue_is_covered():
    """A name added to the registry must declare its sizes here: the faces of the tested names answer,
    an unknown name and a missing face are refused."""
    for name in list(LAWS) + UNDECLARED + ["MODUL"]:
        assert set(sim.umat_sizes(name, thermomechanical=name == "EPKCP_closed")) == {"nprops", "nstatev"}
    with pytest.raises(ValueError, match="not a law of the library"):
        sim.umat_sizes("NOLAW")
    with pytest.raises(ValueError, match="no thermomechanical face"):
        sim.umat_sizes("EPCHA", thermomechanical=True)


def test_solver_refuses_short_props():
    step = StepMeca(control=["strain"] + ["stress"] * 5, value=[0.01, 0, 0, 0, 0, 0], time=1.0, ninc=2)
    with pytest.raises(ValueError, match="EPICP: props holds 5 values, at least 6 are needed"):
        solve(step, "EPICP", LAWS["EPICP"][0][:-1], 8, T_init=293.15)
