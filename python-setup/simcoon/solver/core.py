"""solve(): drive the C++ material-point solver in memory."""

from __future__ import annotations

import contextlib
import warnings
from functools import lru_cache
from typing import Any, Callable, Optional, Sequence, Union

import numpy as np

import simcoon._core as _core
from simcoon.pyumat import UMAT_NAME, registered

from .blocks import Block, StepMeca, StepThermomeca
from .maps import INTEGRATORS, NCP_METHODS, TANGENT_MODES, as_code, kinematic_code, tangent_default
from .micromechanics import MeanFieldScheme, _scheme_pair, to_phase_dicts, euler_angles
from .results import SolverResults


def _warn_at_start(umat_name, props, blocks):
    """Raise the start warnings of a built-in law (``umat_start_warnings``) once per solve."""
    thermomechanical = any(isinstance(st, StepThermomeca) for b in blocks for st in b.steps)
    for message in _core.umat_start_warnings(
        umat_name, np.asarray(props, dtype=float).ravel(), thermomechanical
    ):
        warnings.warn(message, RuntimeWarning, stacklevel=3)


@lru_cache(maxsize=32)
def _named_backend(name):
    """Resolve each installed solver once, without caching a result or a path."""
    from importlib.metadata import entry_points

    matches = entry_points(group="simcoon.solver_backends", name=name)
    if not matches:
        raise NameError(f"No solver backend named {name!r}. Is its plugin installed?")
    if len(matches) > 1:
        providers = ", ".join(sorted(ep.value for ep in matches))
        raise ValueError(f"Multiple providers for solver backend {name!r}: {providers}")
    (entry,) = matches
    provider = entry.load()
    if not callable(provider):
        raise TypeError("solver backend must be callable")
    return provider


def _resolve_backend(backend):
    if backend is None:
        return _core.solver_run
    if isinstance(backend, str):
        return _named_backend(backend.lower())
    if not callable(backend):
        raise TypeError("solver backend must be callable")
    return backend


def solve(
    blocks: Union[Block, StepMeca, Sequence[Union[Block, StepMeca]]],
    umat_name: Union[str, Any, Callable],
    props: Optional[Sequence[float]] = None,
    nstatev: Optional[int] = None,
    T_init: float = 293.15,
    corate: Union[str, int, None] = None,
    tangent_mode: Union[str, int] = tangent_default,
    solver_type: int = 0,
    orientation: Sequence[float] = (0.0, 0.0, 0.0),
    phases: Optional[Sequence[Any]] = None,
    record_tangent: bool = True,
    raise_on_abort: bool = True,
    kinematic_form: Union[str, int, None] = None,
    ncp: str = "fischer_burmeister",
    integrator: str = "default",
    *,
    backend: str | Callable | None = None,
    **params,
) -> SolverResults:
    """Solve a homogeneous loading path in memory.

    Parameters
    ----------
    blocks : Block, StepMeca or sequence of them
        The loading path. Bare steps are wrapped in a small-strain Block.
    umat_name : str, PythonUMAT or callable
        Constitutive model: either the name of a built-in model (five letters,
        e.g. 'ELISO', 'EPICP', 'MODUL', or a `_closed` name; a legacy name runs the modular engine,
        its `_closed` form the dedicated kernel when one exists) or a constitutive law written in Python
        (a :class:`simcoon.PythonUMAT` instance, or any callable with its
        ``integrate`` keyword signature). A Python law is registered under the
        ``PYEXT`` name for the duration of the call and integrated by the C++
        solver exactly like a built-in kernel.
    props : array-like, optional
        Material properties. Required for a built-in model; defaults to the
        ``props`` attribute of a Python law.
    nstatev : int, optional
        Number of internal state variables. Required for a built-in model;
        defaults to the ``nstatev`` attribute of a Python law.
    T_init : float
        Initial temperature.
    corate : str, int or None
        Former name of ``kinematic_form``: the same value under either name.
    kinematic_form : str, int or None
        Kinematic form of the finite-strain constitutive update, one value:

        - ``"total"``: the strain-space framework of Miehe, Apel and Lambrecht
          (2002); the law works on the material logarithmic strain ln U, a
          state function of F, and on the stress T dual to it. No rate is
          involved; log-strain box laws and hyperelastic laws built on F; no
          ``"logarithmic"`` nor ``"small_strain"`` control.
        - an objective rate (see CORATE_TYPES, name or code): the rate form
          with that rate; the law works on ln V (logarithmic rates) and the
          Kirchhoff stress tau.
        - ``"rate"``, or None (default): the rate form with 'logarithmic_R' —
          the exact polar rotation, whose frame increment DR = R1 R0^T makes
          the tangent transport exact even with rotated internal-variable
          history (the XBM 'logarithmic' rate keeps a small tangent residual
          there). Under the rate form MODUL requires log_R (the modular Hencky
          composition).
    tangent_mode : str or int
        Tangent operator handed to the global Newton: 'none' (the elastic
        operator), 'continuum' or 'algorithmic' (default), the consistent
        operator of the local integrator that ran (see ``integrator``).
    solver_type : int
        0 = classic Newton-Raphson (default), 1 = RNL (control_type 1 only).
    orientation : simcoon.Rotation, dict or sequence of 3 floats
        Orientation of the material frame: a ``Rotation``, or its Euler angles
        ``(psi, theta, phi)`` in degrees (see
        :func:`~simcoon.solver.micromechanics.as_rotation`); applied actively,
        material frame to global frame.
    phases : sequence, optional
        Sub-phases of a mean-field model (MIMTN, MISCN, MIHEN, MIPLN): the
        Ellipsoid / Layer objects of :mod:`simcoon.solver.micromechanics`, or the
        dicts they convert to. Leave it None for every single-phase model.
    record_tangent : bool
        Capture the tangent operator history ('TangentMatrix' or the coupled
        thermomechanical tangents).
    raise_on_abort : bool
        Raise a RuntimeError when the solver aborts early (status != 0)
        instead of returning the partial history. The solver aborts when the
        Newton loop does not converge at the minimal increment, or when the
        increment falls below ``Dn_mini`` with ``inforce=0``.
    ncp : str
        Complementarity function of the local return mapping:
        'fischer_burmeister' (default); 'min', the classic cutting-plane step
        on a single surface with a Fischer-Burmeister fallback: about half the
        local iterations for isotropic or linear (Prager) kinematic hardening,
        the same return to the local tolerance; 'active_set', the min step on
        every row, coupled surfaces solved together on their active set, the
        same fallback (it pays under the closest point on the
        transformation-dominated paths of the SMA laws). Read by the laws
        whose local solve takes it (the UMAT catalog lists them); the cutting
        plane refuses 'min' and 'active_set' for an Armstrong-Frederick back
        stress and for the SMA laws (its iterates integrate the back stress or
        the transformation strain), the closest point takes every function
        (one backward-Euler system, the same root). Any other law raises
        ValueError for a function other than the default. See the UMAT
        catalog.
    integrator : str, optional
        Local integrator of the laws with a return mapping: 'default', the
        law's own (closest point for the unified SMA laws SMADI, SMADC, SMAAI,
        SMAAC, SMRDI, SMRDC, SMRAI, SMRAC, cutting plane for every other law);
        'cutting_plane'; or 'closest_point', the backward-Euler closest-point
        projection, a different discrete update (EPCHA: 1 to 2 % apart on
        coarse increments) with its exact operator. The C++ solver and the
        dispatch resolve 'default' the same way. 'closest_point' is
        served by the modular engine (MODUL and
        the legacy names it serves, mechanical and thermomechanical), the
        dedicated EPICP_closed, EPCHA_closed, EPKCP_closed, EPJCK and the SMA
        kernels: any other law raises ValueError. Inside MODUL, a Tresca or
        Drucker row keeps the cutting plane.
    backend : callable or str, optional
        Evaluate the whole path with a callable or a named entry point in
        ``simcoon.solver_backends``. The callable takes the keyword arguments
        of ``simcoon._core.solver_run`` and returns the same history dict.
        Named providers are cached across calls. Restart the interpreter
        after changing installed plugins.
        The default uses the C++ solver without scanning installed packages.
    **params
        Numeric solver controls forwarded to the C++ loop: div_tnew_dt,
        mul_tnew_dt, miniter, maxiter, inforce, precision, precision_rel,
        lambda_solver (penalty stiffness of the strain-driven components).
        ``precision`` is the absolute tolerance on the norm of the global
        residual (default 1e-6). ``precision_rel > 0`` makes it
        ``max(precision, precision_rel * |tau|)``, ``|tau|`` the norm of the
        Kirchhoff stress (Voigt): a stress-scaled criterion, independent of the
        stress unit (1e-7 to 1e-8 is typical); 0, the default, keeps the
        absolute one.

    Returns
    -------
    SolverResults
        History of the converged increments (fedoo-style data layout).
    """
    if isinstance(blocks, (Block, StepMeca)):
        blocks = [blocks]
    blocks = [b if isinstance(b, Block) else Block(steps=[b]) for b in blocks]

    if isinstance(umat_name, MeanFieldScheme):   # a mean-field scheme carries its name and props
        umat_name, props = _scheme_pair(umat_name, props)
    if isinstance(umat_name, str):
        umat_name, props = _scheme_pair(umat_name, props)
        if props is None or nstatev is None:
            raise TypeError(
                "props and nstatev are required when umat_name is a built-in model name"
            )
        law_ctx = contextlib.nullcontext()
        _warn_at_start(umat_name, props, blocks)
    else:
        # Python law: served under PYEXT for the duration of the solve. The thermomechanical
        # dispatch (select_umat_T) has no PYEXT entry, so reject those blocks here with a clear
        # message instead of a C++ "Unknown umat name" from deep inside the solve.
        for b in blocks:
            if any(isinstance(st, StepThermomeca) for st in b.steps):
                raise TypeError(
                    "a constitutive law written in Python (PYEXT) cannot serve a thermomechanical "
                    "block: only the mechanical dispatch supports it. Use a built-in "
                    "thermomechanical UMAT name, or drive the coupling from Python."
                )
        if props is None:
            props = getattr(umat_name, "props", np.zeros(0))
        if nstatev is None:
            nstatev = getattr(umat_name, "nstatev", 0)
        law_ctx = registered(umat_name)
        umat_name = UMAT_NAME

    corate_type = kinematic_code(kinematic_form, corate)
    run_params = dict(params)
    # Migration message of 2.x, removed in 3.0 (CHANGELOG.md, "Planned for 3.0")
    if isinstance(tangent_mode, (str, int)) and tangent_mode in ("closest_point", 3):
        raise ValueError("tangent_mode 'closest_point' (3) is no longer a tangent choice: give "
                         "integrator='closest_point' with tangent_mode='algorithmic'")
    run_params["tangent_mode"] = as_code(tangent_mode, TANGENT_MODES, "tangent mode")
    if not isinstance(ncp, str) or ncp not in NCP_METHODS:
        raise ValueError(f"ncp must be one of {sorted(NCP_METHODS)}; got {ncp!r}")
    run_params["ncp"] = NCP_METHODS[ncp]
    if not isinstance(integrator, str) or integrator not in INTEGRATORS:
        raise ValueError(f"integrator must be one of {sorted(INTEGRATORS)}; got {integrator!r}")
    run_params["integrator"] = INTEGRATORS[integrator]

    blocks_py = []
    T_run = float(T_init)
    for b in blocks:
        blocks_py.append(b.to_dict(T_run))
        T_run = b.T_end(T_run)

    # Sub-phases of a mean-field model (MIMTN, MISCN, MIHEN, MIPLN): dataclasses are accepted
    # as readily as the dicts the binding reads.
    phases_py = None if phases is None else to_phase_dicts(phases)

    run = _resolve_backend(backend)
    with law_ctx:
        raw = run(
            blocks=blocks_py,
            T_init=float(T_init),
            umat_name=umat_name,
            props=np.asarray(props, dtype=float).ravel(),
            nstatev=int(nstatev),
            orientation=euler_angles(orientation),
            solver_type=int(solver_type),
            corate_type=corate_type,
            params=run_params,
            record_tangent=bool(record_tangent),
            phases=phases_py,
        )
    if backend is not None and (not isinstance(raw, dict) or "status" not in raw):
        raise TypeError("solver backend must return a history dict with a status")
    res = SolverResults(raw, [bd["control_type"] > 1 for bd in blocks_py], corate_type)
    if raise_on_abort and res.status != 0:
        raise RuntimeError(
            f"the solver aborted early after {len(res)} recorded increments "
            "(status=1); pass raise_on_abort=False to inspect the partial history"
        )
    return res
