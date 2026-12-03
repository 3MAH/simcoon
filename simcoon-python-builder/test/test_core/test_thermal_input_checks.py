"""Thermal inputs of the thermomechanical laws: a start call refuses a non-positive density,
heat capacity or absolute temperature, which used to give a finite but wrong heat or a silent NaN;
afterwards a temperature that is not admissible is a trial state, hence a step cut."""
import numpy as np
import pytest

import simcoon as sim

RHO, C_P = 7.8e-9, 4.6e8
ELISO = [RHO, C_P, 210000.0, 0.3, 1.2e-5]
EPICP = ELISO + [300.0, 500.0, 0.4]
SMADI = [5.5, 0.5, 0.5, 0, 67538.0, 67538.0, 0.349, 0.349, 1e-6, 1e-6, 0.0, 0.0418, 0.021, 0.0,
         10.0, 10.0, 300.0, 290.0, 295.0, 305.0, 0.2, 0.2, 0.2, 0.2, 300.0, 0.2, 2.0, 1e-6, 1e-3,
         1.0, 1e8]
LAWS = {"ELISO": (ELISO, 1), "EPICP": (EPICP, 8), "SMADI": (SMADI, 17)}


def call(name, props=None, T=293.15, DT=1.0, start=True, n=2, statev=None):
    reference, nstatev = LAWS[name]
    props = np.asfortranarray(np.tile(np.array(reference if props is None else props, float)[:, None], (1, n)))
    z6 = np.zeros((6, n), order="F")
    De = z6.copy()
    De[0] = 1e-4
    I = np.asfortranarray(np.repeat(np.eye(3)[:, :, None], n, axis=2))
    statev = np.zeros((nstatev, n), order="F") if statev is None else statev
    return sim.umat_T(name, z6, De, z6.copy(), I, props, statev, 0.0, 1.0, np.zeros((4, n), order="F"),
                      np.zeros((3, n), order="F"), np.full(n, float(T)), np.full(n, float(DT)), start=start)


@pytest.mark.parametrize("name", LAWS)
def test_valid_start_runs(name):
    out = call(name)
    assert np.isfinite(out[0]).all() and np.isfinite(out[4]).all()


@pytest.mark.parametrize("name", LAWS)
@pytest.mark.parametrize("index, what", [(0, "rho"), (1, "c_p")])
@pytest.mark.parametrize("value", [0.0, -1.0, np.nan])
def test_start_refuses_nonpositive_density_and_capacity(name, index, what, value):
    props = list(LAWS[name][0])
    props[index] = value
    with pytest.raises(ValueError, match=rf"{name} \(thermomechanical\).*{what}"):
        call(name, props)


def test_start_refuses_a_nonpositive_martensite_capacity():
    props = list(SMADI)
    props[2] = 0.0
    with pytest.raises(ValueError, match="c_p\\^M"):
        call("SMADI", props)


@pytest.mark.parametrize("name", LAWS)
@pytest.mark.parametrize("T, DT", [(0.0, 1.0), (-10.0, 1.0), (20.0, -25.0), (np.nan, 0.0), (293.15, np.inf)])
def test_start_refuses_a_temperature_that_is_not_absolute(name, T, DT):
    with pytest.raises(ValueError, match="T"):
        call(name, T=T, DT=DT)


@pytest.mark.parametrize("name", LAWS)
@pytest.mark.parametrize("T, DT", [(293.15, -300.0), (-1.0, 0.0), (293.15, np.nan)])
def test_after_the_start_an_inadmissible_temperature_is_a_step_cut(name, T, DT):
    statev = call(name)[1]
    with pytest.raises(sim.StepCut):
        call(name, T=T, DT=DT, start=False, statev=np.asfortranarray(statev))


def test_one_bad_point_of_a_batch_is_named_at_start():
    props = np.asfortranarray(np.tile(np.array(ELISO)[:, None], (1, 3)))
    props[1, 2] = -C_P
    z6 = np.zeros((6, 3), order="F")
    I = np.asfortranarray(np.repeat(np.eye(3)[:, :, None], 3, axis=2))
    with pytest.raises(ValueError, match="c_p"):
        sim.umat_T("ELISO", z6, z6.copy(), z6.copy(), I, props, np.zeros((1, 3), order="F"), 0.0, 1.0,
                   np.zeros((4, 3), order="F"), np.zeros((3, 3), order="F"), np.full(3, 293.15), np.zeros(3),
                   start=True)
