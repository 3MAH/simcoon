"""An external solver gets one complete path and returns the usual history."""

from importlib import metadata

import numpy as np
import pytest
import simcoon as sim
from simcoon.solver import StepMeca, solve


def run(**kwargs):
    steps = [
        StepMeca("strain", value=[target] + [0.0] * 5, ninc=2)
        for target in (0.001, 0.0)
    ]
    return solve(steps, "ELISO", [70000.0, 0.3, 0.0], 1, **kwargs)


def test_callable_receives_whole_path_once(monkeypatch):
    def unexpected(**kwargs):
        pytest.fail("native and explicit backends should not scan packages")

    monkeypatch.setattr(metadata, "entry_points", unexpected)
    reference = run()
    calls = []

    def external(**problem):
        calls.append(problem)
        return sim._core.solver_run(**problem)

    result = run(backend=external, precision=1e-8, record_tangent=False)
    (request,) = calls
    assert len(request["blocks"]) == 2
    assert request["params"]["precision"] == 1e-8
    assert "TangentMatrix" not in result.field_data
    np.testing.assert_array_equal(result["Stress"], reference["Stress"])
    np.testing.assert_array_equal(result["Time"], reference["Time"])


def test_repeated_paths_reuse_only_the_named_provider(monkeypatch):
    lookups = []

    def discover(*, group, name):
        lookups.append((group, name))
        return [metadata.EntryPoint(name, "simcoon._core:solver_run", group)]

    monkeypatch.setattr(metadata, "entry_points", discover)
    first = run(backend="Repeated", record_tangent=False)
    second = run(backend="repeated", record_tangent=True)
    assert lookups == [("simcoon.solver_backends", "repeated")]
    assert "TangentMatrix" not in first.field_data
    assert "TangentMatrix" in second.field_data


def test_named_solver_and_abort_policy(monkeypatch):
    def discover(*, group, name):
        assert (group, name) == ("simcoon.solver_backends", "example")
        return [metadata.EntryPoint(name, "simcoon._core:solver_run", group)]

    monkeypatch.setattr(metadata, "entry_points", discover)
    assert len(run(backend="Example")) == 4

    def aborted(**problem):
        problem["blocks"] = problem["blocks"][:1]
        return dict(sim._core.solver_run(**problem), status=1)

    with pytest.raises(RuntimeError, match="aborted early"):
        run(backend=aborted)
    partial = run(backend=aborted, raise_on_abort=False)
    assert partial.status == 1 and len(partial) == 2


def test_backend_errors_never_retry_on_cpu(monkeypatch):
    monkeypatch.setattr(metadata, "entry_points", lambda **kw: [])
    with pytest.raises(NameError, match="missing"):
        run(backend="missing")
    entry = metadata.EntryPoint("duplicate", "numpy:sum", "simcoon.solver_backends")
    monkeypatch.setattr(metadata, "entry_points", lambda **kw: [entry, entry])
    with pytest.raises(ValueError, match="Multiple providers"):
        run(backend="duplicate")
    with pytest.raises(TypeError, match="callable"):
        run(backend=1)
    with pytest.raises(TypeError, match="status"):
        run(backend=lambda **kw: {})


def test_python_law_restored_after_backend_error():
    def failed(**problem):
        assert problem["umat_name"] == "PYEXT"
        assert sim.pyumat.current() is law
        raise RuntimeError("device error")

    def law(**kwargs):
        pytest.fail("no point callback expected")

    before = sim.pyumat.current()
    with pytest.raises(RuntimeError, match="device error"):
        solve(StepMeca("strain", value=[0.0] * 6), law, backend=failed)
    assert sim.pyumat.current() is before
