"""Unified SMA laws with C_M < C_A: the forward and reverse transformation lines cross at high
stress. The solver and the start call of sim.umat / sim.umat_T warn with the admissible Mises stress
(umat_start_warnings), and a transformation active beyond it stops the computation instead of
dissipating a negative energy."""
import warnings

import numpy as np
import pytest

import simcoon as sim
from simcoon.solver import StepMeca, StepThermomeca, solve

_UNIAXIAL = ["strain"] + ["stress"] * 5
col = lambda a: np.asfortranarray(np.asarray(a, dtype=float).reshape(-1, 1))


def smadi(C_A, C_M):
    return [0, 70000.0, 70000.0, 0.3, 0.3, 1e-6, 1e-6, 0.0, 0.05, 0.021, 0.0, C_A, C_M,
            220.65, 200.65, 240.65, 260.65, 0.3, 0.3, 0.3, 0.3, 400.0, 0.0, 2.0,
            1e-6, 1e-3, 1.0, 1e8]


def _loop(props, T, **kw):
    steps = [StepMeca(control=_UNIAXIAL, value=[0.06, 0, 0, 0, 0, 0], time=1.0, ninc=100, Dn_mini=0.01),
             StepMeca(control=_UNIAXIAL, value=[0.0] * 6, time=1.0, ninc=100, Dn_mini=0.01)]
    return solve(steps, "SMADI", props, 17, T_init=T, corate=3, **kw)


def test_limit_from_props():
    lim = sim.sma_dissipation_limit("SMADI", np.array(smadi(6.0, 5.0)))
    assert lim["D"] < 0.0 and lim["Y0t"] > 0.0
    # threshold Y0t + D Hcur sigma vanishes at the limit (Hmin = 0, sigmacrit = 0)
    s = lim["sigma_limit"]
    assert lim["Y0t"] + lim["D"] * 0.05 * (1.0 - np.exp(-0.021 * s)) * s == pytest.approx(0.0, abs=1e-9)
    assert np.isinf(sim.sma_dissipation_limit("SMADI", np.array(smadi(5.0, 6.0)))["sigma_limit"])
    assert np.isinf(sim.sma_dissipation_limit("SMADI", np.array(smadi(5.0, 5.0)))["sigma_limit"])
    with pytest.raises(ValueError):
        sim.sma_dissipation_limit("EPICP", np.array(smadi(6.0, 5.0)))


def test_thermomechanical_props_layout():
    mech = sim.sma_dissipation_limit("SMADI", np.array(smadi(6.0, 5.0)))
    thermo = sim.sma_dissipation_limit("SMADI", np.array([1e-9, 500.0, 500.0] + smadi(6.0, 5.0)), True)
    assert thermo == mech


@pytest.mark.parametrize("kw", [dict(tangent_mode=2), dict(integrator="closest_point")])
def test_solver_warns_once_and_runs_below_the_limit(kw):
    props = smadi(6.0, 5.0)
    with pytest.warns(RuntimeWarning, match="C_M < C_A") as record:
        r = _loop(props, 290.0, **kw)
    assert len(record) == 1
    assert np.max(r["Stress"][0]) < sim.sma_dissipation_limit("SMADI", np.array(props))["sigma_limit"]
    assert r["Wm"][3][-1] > 0.0


@pytest.mark.parametrize("kw", [dict(tangent_mode=2), dict(integrator="closest_point")])
def test_solver_stops_beyond_the_limit(kw):
    with pytest.warns(RuntimeWarning, match="C_M < C_A"):
        with pytest.raises(RuntimeError, match="negative dissipation of the forward transformation"):
            _loop(smadi(10.0, 4.0), 400.0, **kw)


@pytest.mark.parametrize("integrator", ["cutting_plane", "closest_point"])
def test_coarse_increments_below_the_limit_run(integrator):
    """A trial state of the solver beyond the limit is a step cut, not the end of the run."""
    props = smadi(6.0, 5.0)
    steps = [StepMeca(control=_UNIAXIAL, value=[0.05, 0, 0, 0, 0, 0], time=1.0, ninc=2, Dn_mini=0.01),
             StepMeca(control=_UNIAXIAL, value=[0.0] * 6, time=1.0, ninc=2, Dn_mini=0.01)]
    with pytest.warns(RuntimeWarning, match="C_M < C_A"):
        r = solve(steps, "SMADI", props, 17, T_init=290.0, corate=3, integrator=integrator)
    assert np.max(r["Stress"][0]) < 0.5 * sim.sma_dissipation_limit("SMADI", np.array(props))["sigma_limit"]


def test_no_warning_when_the_lines_do_not_cross():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = _loop(smadi(4.0, 10.0), 400.0, tangent_mode=2)
    assert r.status == 0


def test_thermomechanical_solver_warns_and_stops():
    props = [1e-9, 500.0, 500.0] + smadi(10.0, 4.0)
    step = StepThermomeca(control=_UNIAXIAL, value=[0.06, 0, 0, 0, 0, 0], time=1.0, ninc=100,
                          Dn_mini=0.01)
    with pytest.warns(RuntimeWarning, match="C_M < C_A"):
        with pytest.raises(RuntimeError, match="negative dissipation"):
            solve(step, "SMADI", props, 17, T_init=400.0, corate=3)


def _batched_start_call(e11, integrator, n=4):
    props = np.asfortranarray(np.tile(col(smadi(10.0, 4.0)), (1, n)))
    e = np.zeros((6, n), order="F")
    De = np.zeros((6, n), order="F")
    De[0], De[1], De[2] = e11, -0.3 * e11, -0.3 * e11
    s = np.zeros((6, n), order="F")
    sv = np.zeros((17, n), order="F")
    F = np.asfortranarray(np.repeat(np.eye(3)[:, :, None], n, axis=2))
    return sim.umat("SMADI", e, De, F, F, s, F, props, sv, 0.0, 1.0, np.zeros((4, n), order="F"),
                    temp=np.full(n, 400.0), start=True, integrator=integrator)


def test_batched_umat_raises():
    """sim.umat over several points: the exception of one point surfaces after the parallel loop."""
    with pytest.warns(RuntimeWarning, match="C_M < C_A"):
        with pytest.raises(sim.StepCut, match="negative dissipation") as error:
            _batched_start_call(0.03, "cutting_plane")
    assert error.value.ratio == 0.5  # a trial state: the host retries with a smaller increment


def test_batched_closest_point_raises_on_converged_increments():
    """The check runs on converged increments only. Beyond the limit the closest-point solve
    converges for some increments and asks for a step cut for others, depending on the platform."""
    messages = []
    with pytest.warns(RuntimeWarning, match="C_M < C_A"):
        for e11 in np.linspace(0.010, 0.012, 21):
            with pytest.raises(RuntimeError) as error:
                _batched_start_call(e11, "closest_point")
            messages.append(str(error.value))
    assert all("negative dissipation" in m or "step cut" in m for m in messages)
    assert any("negative dissipation" in m for m in messages)


def _point_call(props, start, n=None, thermo=False):
    n = props.shape[1] if n is None else n
    z6 = np.zeros((6, n), order="F")
    I = np.asfortranarray(np.repeat(np.eye(3)[:, :, None], n, axis=2))
    sv = np.zeros((17, n), order="F")
    if thermo:
        return sim.umat_T("SMADI", z6, z6.copy(), z6.copy(), I, props, sv, 0.0, 1.0,
                          np.zeros((4, n), order="F"), np.zeros((3, n), order="F"),
                          np.full(n, 290.0), np.zeros(n), start=start)
    return sim.umat("SMADI", z6, z6.copy(), I, I, z6.copy(), I, props, sv, 0.0, 1.0,
                    np.zeros((4, n), order="F"), temp=np.full(n, 290.0), start=start)


def test_start_warnings_messages():
    props = np.array(smadi(6.0, 5.0))
    limit = sim.sma_dissipation_limit("SMADI", props)["sigma_limit"]
    messages = sim.umat_start_warnings("SMADI", props)
    assert len(messages) == 1 and "C_M < C_A" in messages[0] and f"{limit:.6g}" in messages[0]
    assert sim.umat_start_warnings("SMADI", np.array(smadi(5.0, 6.0))) == []
    assert sim.umat_start_warnings("EPICP", np.array([70000.0, 0.3, 1e-5, 300.0, 1000.0, 0.3])) == []
    assert sim.umat_start_warnings("NOLAW", props) == []
    thermo = sim.umat_start_warnings("SMADI", np.array([1e-9, 500.0, 500.0] + smadi(6.0, 5.0)), True)
    assert thermo == messages


def test_umat_start_call_warns_once_per_material():
    n = 6
    same = np.asfortranarray(np.tile(col(smadi(6.0, 5.0)), (1, n)))
    with pytest.warns(RuntimeWarning, match="C_M < C_A") as record:
        _point_call(same, True)
    assert len(record) == 1
    with pytest.warns(RuntimeWarning, match="C_M < C_A") as record:
        _point_call(col(smadi(6.0, 5.0)), True, n=n)
    assert len(record) == 1

    two = same.copy()
    two[:, 3:] = col(smadi(7.0, 5.0))
    two[:, 5] = smadi(5.0, 6.0)
    with pytest.warns(RuntimeWarning, match="C_M < C_A") as record:
        _point_call(two, True)
    assert len(record) == 2


def test_umat_start_call_caps_the_messages():
    n = 8
    props = np.asfortranarray(np.column_stack([smadi(6.0 + 0.1 * i, 5.0) for i in range(n)]))
    with pytest.warns(RuntimeWarning) as record:
        _point_call(props, True)
    assert len(record) == 4
    assert "not shown" in str(record[-1].message)


def test_umat_warns_on_the_start_call_only():
    props = col(smadi(6.0, 5.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _point_call(props, False)
        _point_call(col(smadi(5.0, 6.0)), True)


def test_umat_T_start_call_warns():
    props = col([1e-9, 500.0, 500.0] + smadi(6.0, 5.0))
    with pytest.warns(RuntimeWarning, match="C_M < C_A") as record:
        _point_call(props, True, n=3, thermo=True)
    assert len(record) == 1
