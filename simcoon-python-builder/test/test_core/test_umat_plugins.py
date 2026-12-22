"""An installed provider handles a whole batch independently of PYEXT."""

from importlib import metadata

import pytest
import simcoon as sim


def test_native_umat_does_not_scan_packages(monkeypatch):
    def unexpected(**kwargs):
        pytest.fail("the built-in UMAT should not scan installed packages")

    monkeypatch.setattr(metadata, "entry_points", unexpected)
    assert sim.get_umat() is sim.get_umat("umat") is sim.umat


def test_resolve_once_without_replacing_native_or_registered_law(monkeypatch):
    lookups = []

    def discover(*, group, name):
        lookups.append((group, name))
        return [metadata.EntryPoint(name, "simcoon:umat_sizes", group)]

    monkeypatch.setattr(metadata, "entry_points", discover)
    native = sim.umat
    with sim.registered(lambda **kwargs: None) as law:
        provider = sim.get_umat("Example")
        assert provider is sim.umat_sizes
        assert sim.pyumat.current() is law
        assert sim.umat is native
    assert lookups == [("simcoon.umat_backends", "example")]


@pytest.mark.parametrize(
    "targets, error, message",
    [
        ([], NameError, "example"),
        (["numpy:sum", "numpy:max"], ValueError, "Multiple providers"),
        (["numpy:pi"], TypeError, "callable"),
        (["missing_example:umat"], ModuleNotFoundError, "missing_example"),
    ],
)
def test_invalid_backend_never_falls_back(monkeypatch, targets, error, message):
    def discover(*, group, name):
        return [metadata.EntryPoint(name, target, group) for target in targets]

    monkeypatch.setattr(metadata, "entry_points", discover)
    with pytest.raises(error, match=message):
        sim.get_umat("example")
