In-memory Python solver
================================

The ``simcoon.solver`` package drives the C++ material-point solver directly
from Python: the loading path is defined with :class:`~simcoon.solver.Block`
and :class:`~simcoon.solver.StepMeca` / :class:`~simcoon.solver.StepThermomeca`
objects, and the results come back as numpy arrays — no ``path.txt``,
``output.dat`` or result files involved. Since simcoon 2.0 this package *is*
``sim.solver``, JSON is the only file format it reads, and the pre-2.0 text
inputs are converted once with ``scripts/legacy_to_json.py``.

Quick start
-----------

A uniaxial tension test on an elastic isotropic material:

.. code-block:: python

    import numpy as np
    from simcoon import solver

    step = solver.StepMeca(
        control=['strain'] + ['stress'] * 5,   # E11 driven, lateral stress-free
        value=[0.01, 0, 0, 0, 0, 0],           # targets, Voigt order [11,22,33,12,13,23]
        time=1.0, ninc=100,
    )
    res = solver.solve(step, "ELISO", [70000., 0.3, 1.E-5], nstatev=1)

    stress = res["Stress"]     # Cauchy stress history, shape (6, N)
    strain = res["Strain"]     # strain history (logarithmic for the default rate), shape (6, N)

Results follow the fedoo ``DataSet`` conventions — components first, one
column per increment — so they interoperate directly with fedoo utilities
(e.g. ``fedoo.util.voigt_tensors.StressTensorList(res["Stress"])``).
Available fields include ``Stress`` (Cauchy), ``Kirchhoff``, ``PKII``,
``Strain`` (the strain of the objective rate: logarithmic for the default rate, Almansi
for ``"truesdell"``), ``LogStrain`` (:math:`\ln\mathbf{V}` from :math:`\mathbf{F}`, exact
whatever the rate), ``GreenLagrange``, ``F``, ``R``,
``DR`` (``(3, 3, N)``),
``TangentMatrix`` (``(6, 6, N)``), ``Statev``, ``Wm``, ``Time``, ``Temp`` and,
for thermomechanical runs, ``Q``, ``r``, ``Wt`` and the coupled tangents
``dSdE``, ``dSdT``, ``drdE``, ``drdT``.

External solvers
----------------

Pass a callable as ``backend`` to run a complete loading path in one call.
Simcoon normalizes the inputs, constructs the usual
:class:`~simcoon.solver.SolverResults` and applies ``raise_on_abort``.
For example, a wrapper can inspect a path before running the native solver.

.. code-block:: python

    import simcoon as sim

    def trace(**problem):
        print(problem["umat_name"], len(problem["blocks"]))
        return sim._core.solver_run(**problem)

    res = solver.solve(step, "ELISO", [70000., 0.3, 1.E-5], 1, backend=trace)

An installed package can register the same callable under a lowercase name.
With the following entry point, pass ``backend="example"`` instead of importing it.

.. code-block:: toml

    [project.entry-points."simcoon.solver_backends"]
    example = "example_package:run"

The keyword arguments match ``simcoon._core.solver_run``:
``blocks`` (the list of ``Block.to_dict`` results), ``T_init``, ``umat_name``,
``props``, ``nstatev``, ``orientation``, ``solver_type``, ``corate_type``,
``params``, ``record_tangent`` and ``phases``. The backend owns the increment
loop. It should reject unsupported inputs. Exceptions propagate to the caller.

Return the native history dictionary with ``status`` (0 on success, 1 on
early abort) and one row per recorded increment. A mechanical history has
scalar columns ``time, T, block, cycle, step, inc``, six-component fields
``sigma, tau, PKII, etot, Etot``, ``statev``, four work components ``Wm``
and row-major matrices ``F1, R, DR`` and optionally ``Lt``. Use zero-based
indices. The thermomechanical layout follows the same native contract.

Loading control
---------------

* ``control`` sets each component to ``'strain'`` (kinematically driven) or
  ``'stress'`` (statically driven); mixed control is solved by Newton-Raphson.
* ``Block(control_type=...)`` selects the strain/stress measures:
  ``'small_strain'`` (default), ``'green_lagrange'`` (PKII control),
  ``'logarithmic'`` (Kirchhoff control), ``'biot'``, or the fully kinematic
  ``'F'`` / ``'gradU'`` (9 components of the deformation gradient).
* ``solve(corate=...)`` selects the objective rate for the finite-strain
  control types: ``'jaumann'``, ``'green_naghdi'``, ``'logarithmic'``,
  ``'logarithmic_R'`` (default), ``'truesdell'``, ``'logarithmic_F'``.
  ``'logarithmic_R'`` transports by the exact polar rotation increment
  :math:`\Delta\mathbf{R} = \mathbf{R}_1\mathbf{R}_0^T`, for which the
  tangent transport is exact — including with rotated internal-variable
  history (plasticity at finite rotation).
* ``mode='sinusoidal'`` interpolates the step sinusoidally instead of
  linearly; ``mode='tabular'`` follows a user table passed in memory:

  .. code-block:: python

      t = np.linspace(0.01, 1.0, 100)
      e11 = 0.015 * np.sin(np.pi * t)
      step = solver.StepMeca(control=['strain'] + ['zero'] * 5,
                             mode='tabular',
                             tabular=np.column_stack([t, e11]))

  In a saved path the table is the one input that is not JSON: ``save_path_json``
  writes it as ``<stem>_tab<k>.csv`` next to the JSON (``#`` header naming the
  columns, one row per increment) and the step's ``"tabular"`` entry holds that
  filename; ``load_path_json`` reads it back, comma- or whitespace-separated.
* Cyclic loading repeats the steps of a block: ``Block(steps=[...], ncycle=10)``.
  Tabular steps cannot be cycled (their time column is absolute); unroll the
  cycles into explicit steps instead.
* A rotation rate can be superimposed on the mixed finite-strain control
  types through ``StepMeca(BC_w=...)`` (3x3 spin matrix).

Thermomechanical loading
------------------------

:class:`~simcoon.solver.StepThermomeca` activates the coupled heat equation
(block type 2, any control type: under finite strain with ``kinematic_form``
``"rate"`` (log_R) or ``"total"``, see :doc:`solver`), with ``thermal_control`` set to
``'temperature'`` (ramp to ``T_final``), ``'heat_flux'`` (prescribed ``Q``) or
``'convection'`` (0D convection with coefficient ``q_conv``):

.. code-block:: python

    step = solver.StepThermomeca(control=['stress'] * 6, value=[0.] * 6,
                                 T_final=340., ninc=50)
    # ELISO thermomechanical props: rho, c_p, E, nu, alpha
    res = solver.solve(step, "ELISO", [1.E-9, 1., 70000., 0.3, 1.E-5], nstatev=1)

Mechanical steps (:class:`~simcoon.solver.StepMeca`) also accept ``T_final``:
the temperature then ramps as an imposed condition of the mechanical problem
(thermal expansion without the heat equation).

Tabular thermomechanical steps support the three thermal controls: with
``thermal_control='temperature'`` the table carries a T column when
``tabular_T=True`` (constant temperature otherwise); with ``'heat_flux'`` the
thermal column is the prescribed flux Q; with ``'convection'`` there is no
thermal column and ``q_conv`` applies.

For finite-element couplers, the point-wise thermomechanical UMAT batch entry
``sim.umat_T(...)`` complements ``sim.umat(...)``; it returns
``(sigma, statev, Wm, Wt, r, dSdE, dSdT, drdE, drdT)``, with ``r`` the heat of the
increment per reference volume (see :doc:`output`). With ``F0`` and ``F1`` it runs
under finite strain, for every law, in the rate form under log_R
(``kinematic_form="rate"``, the default) or in the total form
(``kinematic_form="total"``); the stress is Cauchy in and out, as for ``sim.umat``,
and the kernels run in the lab frame transported by ``DR`` (as ``sim.umat``: anisotropy
axes are not convected there, unlike in the solver).
``tangent_output`` selects the derivatives, as for ``sim.umat``: ``"box"`` (default),
``"material"`` (:math:`\partial\mathbf{S}/\partial\mathbf{E}`,
:math:`\partial\mathbf{S}/\partial\theta`, :math:`\partial r/\partial\mathbf{E}`, total
Lagrangian) or ``"spatial"`` (the Cauchy Lie tangent,
:math:`\partial\boldsymbol\sigma/\partial\theta` and the heat per current volume,
:math:`r/J` with
:math:`\partial(r/J)/\partial\mathbf{d} = (\mathbf{F}\,\partial r/\partial\mathbf{E}\,\mathbf{F}^{T} - r\,\mathbf{I})/J`,
updated Lagrangian); ``"box"`` and ``"material"`` keep the heat per reference volume.
``r``, ``drdE`` and ``drdT`` are increments: a heat equation takes ``r/dtime``,
``drdE/dtime`` and ``drdT/dtime``.
``sim.umat`` takes the temperature increment as ``DT=`` (with ``temp=``), so that
thermal expansion follows a prescribed temperature without the heat balance.

Mean-field composites
---------------------

The mean-field models (MIHEN, MIMTN, MISCN, MIPLN) take their sub-phases in memory,
as :class:`~simcoon.solver.micromechanics.Ellipsoid` or
:class:`~simcoon.solver.micromechanics.Layer` objects passed to ``solve(phases=...)``
or ``sim.L_eff(..., phases=...)`` (see :doc:`solver`, ``phases``); their own ``props``
carry only the scheme's settings, ``[mp, np, n_matrix]`` for Mori-Tanaka, plus optional
numerical options (closed-form Eshelby tensors, half-sphere quadrature, Anderson
acceleration; see :doc:`umat_catalog`), or the scheme by name (below). For an orientation distribution,
:func:`~simcoon.solver.micromechanics.discretize_odf` with ``weights="fourier"`` gives the
exact Mori-Tanaka average (isotropic matrix) with a handful of phases. Every orientation
in those objects is a :class:`simcoon.Rotation`: the material frame of a phase
(``material_orientation``) and the geometry of an inclusion or a layer
(``geometry_orientation``). Any of these forms is accepted and coerced:

.. code-block:: python

    from simcoon.solver.micromechanics import Ellipsoid, as_rotation, euler_angles

    fibre = Ellipsoid(umat_name="ELISO", concentration=0.2, nstatev=1,
                      props=[50000., 0.3, 0.], a1=50.,
                      geometry_orientation=sim.Rotation.from_rotvec([0, 0, np.pi / 4]))
    fibre.geometry_orientation = (45., 0., 0.)                       # Euler angles, degrees
    fibre.geometry_orientation = {"psi": 45., "theta": 0., "phi": 0.}  # the JSON form
    euler_angles(fibre.geometry_orientation)   # {'psi': 45.0, 'theta': 0.0, 'phi': 0.0}

The Euler angles are the intrinsic ``'ZXZ'`` sequence the C++ side reads, in degrees
(:math:`\psi` about :math:`z`, :math:`\theta` about the new :math:`x`, :math:`\phi` about
the new :math:`z`): ``as_rotation((psi, theta, phi))`` is
``Rotation.from_euler('ZXZ', [psi, theta, phi], degrees=True)``, applied actively. A phase at that orientation responds with
``R.apply_stiffness(L_local)``, which the test suite pins against the solver and
``L_eff``. The JSON files and the dicts handed to the extension keep the angles;
``euler_angles`` writes them back, with the usual caveat that the decomposition is not
unique at ``theta = 0`` (the z angles merge into ``psi``). ``solve(orientation=...)``
and ``sim.L_eff(umat_name, props, nstatev, orientation=..., phases=...)`` take the
same forms for the frame of the material or of the whole RVE; ``L_eff`` also takes the
phase objects directly.

An orientation distribution splits one phase into phases rotated about a direction,
with concentrations following the ODF:

.. code-block:: python

    from simcoon.solver.micromechanics import Peak, discretize_odf

    peaks = [Peak(method=3, mean=90., s_dev=10.)]     # Gaussian, degrees
    phases = discretize_odf([matrix, fibre], num_phase=1, peaks=peaks, nphases=18,
                            axis=(0., 0., 1.), angle_range=(0., 180.))
    L = sim.L_eff("MIMTN", props, nstatev, phases=phases)

The k-th copy is rotated by ``alpha_k`` about ``axis`` on top of the orientations the
phase already has (``Rotation.from_rotvec(alpha_k * axis) * orientation``), the
material frame following unless ``rotate_material=False``; ``alpha_k`` runs from
``angle_min`` in ``nphases`` equal steps and each copy takes the Simpson integral of
the density over its step, normalised to the parent's concentration. The density is a
director distribution, periodic over 180 degrees: the default half turn is right when
a half turn about ``axis`` maps the inclusion onto itself (``axis`` along or normal to
a principal axis of the inclusion); about any other direction give
``angle_range=(0., 360.)``. The pre-2.0 Euler sweeps are the cases ``axis=(0, 0, 1)``
(psi or phi) and ``axis=(1, 0, 0)`` (theta) from an unrotated phase. The density itself
is ``sim.get_densities_ODF(x, peaks)``, the sum of the :class:`~simcoon.solver.micromechanics.Peak`
profiles (``method``: 1 standard-deviation kernel, 2 hard cut-off, 3 Gaussian,
4 Lorentzian, 5 pseudo-Voigt, 6 Pearson VII, 7 uniform; formulas in the class), useful to
plot a distribution before discretising it; ``Peak.density(x)`` without ``periodic`` is
the plain profile, for a distribution of a parameter rather than of an orientation.

Numerical options by name
~~~~~~~~~~~~~~~~~~~~~~~~~

The props slots of a mean-field model have names: :class:`~simcoon.solver.micromechanics.MoriTanaka`
(``MIMTN``), :class:`~simcoon.solver.micromechanics.SelfConsistent` (``MISCN``),
:class:`~simcoon.solver.micromechanics.Homogeneous` (``MIHEN``) and
:class:`~simcoon.solver.micromechanics.PeriodicLayers` (``MIPLN``) build the exact list the
C++ reads, the trailing options left at their default (the historical behaviour) omitted,
so a scheme gives the same result as the hand-written list, bit for bit. A scheme stands
for the ``(umat_name, props)`` pair in ``solve`` and ``sim.L_eff``, and as the ``props`` of
a sub-phase that is itself a mean-field model, which names that sub-phase (nested
schemes):

.. code-block:: python

    from simcoon.solver.micromechanics import Ellipsoid, MoriTanaka, SelfConsistent

    mt = MoriTanaka(50, 50, n_matrix=0, closed_form=True)           # props [50, 50, 0, 1]
    sc = SelfConsistent(20, 20, 0, closed_form=True, anderson=2, rtol=1e-12)
    L = sim.L_eff(mt, phases=phases)
    res = sim.solver.solve(blocks, sc, nstatev=1, phases=phases)

    # a two-level composite: the inclusion is itself a Mori-Tanaka composite
    cluster = Ellipsoid(number=1, concentration=0.3, a1=3.0,
                        props=MoriTanaka(20, 20, 0), phases=[matrix_2, fibre_2])
    L = sim.L_eff(mt, phases=[matrix, cluster])

The options are checked by name at construction (``rule`` is ``"gauss"`` or
``"half_sphere"``, ``start`` is ``"mori_tanaka"`` or ``"homogeneous"`` with
``n_matrix = -1``, ``anderson`` in [0, 10], ``rtol`` in [0, 1)); the C++ codes 0 and 1 are
accepted for the named choices. ``MeanFieldScheme.from_props(umat_name, props)`` reads a
scheme back from a JSON material or a legacy list. The slot table itself stays in the
catalog (:doc:`umat_catalog`) and in ``multiphase.hpp``.

JSON configuration
------------------

Materials and loading paths round-trip through JSON
(:func:`~simcoon.solver.save_material_json`,
:func:`~simcoon.solver.save_path_json`,
:func:`~simcoon.solver.load_simulation_json`):

.. code-block:: python

    solver.save_material_json("material.json", "ELISO", [70000., 0.3, 1.E-5], 1)
    solver.save_path_json("path.json", [solver.Block(steps=[step])], T_init=293.15)
    res = solver.solve(**solver.load_simulation_json("material.json", "path.json"))

Results can be persisted with ``res.save("run.npz")`` /
``SolverResults.load("run.npz")``, or flattened with ``res.to_dataframe()``.

Legacy text inputs
------------------

JSON is the only format simcoon reads or writes since 2.0: nothing in the package
parses ``path.txt``, ``material.dat``, ``tab_file_<n>.txt`` or ``N<kind><n>.dat``.
A pre-2.0 ``data`` directory is converted once with the migration script shipped in
the repository (not in the package), the tables its mode-3 steps referenced being
rewritten as ``<stem>_tab<k>.csv`` files next to the path JSON:

.. code-block:: bash

    python scripts/legacy_to_json.py data   # writes path.json, material.json, ellipsoids<N>.json, ...

.. code-block:: python

    res = solver.solve(**solver.load_simulation_json("data/material.json", "data/path.json"))

Solver parameters
-----------------

``solve()`` exposes the numeric controls of the adaptive Newton loop as
keyword arguments: ``precision`` (default 1e-6, absolute), ``precision_rel`` (default 0;
``> 0`` makes the tolerance ``max(precision, precision_rel * |tau|)``), ``maxiter``/``miniter``,
``div_tnew_dt``/``mul_tnew_dt`` (time-step cut/growth factors), ``inforce``,
``lambda_solver`` (penalty stiffness of strain-driven components), plus
``tangent_mode`` (``'none'``, ``'continuum'``, ``'algorithmic'`` — default)
and ``solver_type``.

Constitutive laws written in Python
-----------------------------------

``umat_name`` also accepts a law object implementing :class:`simcoon.PythonUMAT`
(numpy, PyTorch, ...): it is registered under the ``PYEXT`` name for the duration
of the call and integrated by the C++ solver like a built-in kernel; ``props`` and
``nstatev`` default to the object's attributes. See :doc:`python_umat`.

API reference
-------------

.. autoclass:: simcoon.solver.StepMeca
   :members:

.. autoclass:: simcoon.solver.StepThermomeca
   :members:

.. autoclass:: simcoon.solver.Block
   :members:

.. autofunction:: simcoon.solver.solve

.. autoclass:: simcoon.solver.SolverResults
   :members:
