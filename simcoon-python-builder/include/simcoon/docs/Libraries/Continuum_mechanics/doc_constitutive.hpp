#pragma once

namespace simcoon_docs {

constexpr auto Ireal = R"pbdoc(
    Returns the fourth order identity tensor :math:`I_{real}` written in Voigt notation.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The fourth order identity tensor :math:`I_{real}` in Voigt notation.

    Notes
    -----
    The tensor is defined as:

    .. math::

        I_{real} = \begin{bmatrix}
        1 & 0 & 0 & 0 & 0 & 0 \\
        0 & 1 & 0 & 0 & 0 & 0 \\
        0 & 0 & 1 & 0 & 0 & 0 \\
        0 & 0 & 0 & 0.5 & 0 & 0 \\
        0 & 0 & 0 & 0 & 0.5 & 0 \\
        0 & 0 & 0 & 0 & 0 & 0.5
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for real
        Ireal = sim.Ireal()
        print(Ireal)
)pbdoc";

constexpr auto Ivol = R"pbdoc(
    Returns the volumetric part of the identity tensor :math:`I_{vol}` written in Voigt notation.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The volumetric part of the identity tensor :math:`I_{vol}` in Voigt notation.

    Notes
    -----
    The tensor is defined as:

    .. math::

        I_{vol} = \begin{bmatrix}
        \frac{1}{3} & \frac{1}{3} & \frac{1}{3} & 0 & 0 & 0 \\
        \frac{1}{3} & \frac{1}{3} & \frac{1}{3} & 0 & 0 & 0 \\
        \frac{1}{3} & \frac{1}{3} & \frac{1}{3} & 0 & 0 & 0 \\
        0 & 0 & 0 & 0 & 0 & 0 \\
        0 & 0 & 0 & 0 & 0 & 0 \\
        0 & 0 & 0 & 0 & 0 & 0
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Ivol
        Ivol = sim.Ivol()
        print(Ivol)
)pbdoc";

constexpr auto Idev = R"pbdoc(
    Returns the deviatoric part of the identity tensor :math:`I_{dev}` written in Voigt notation.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The deviatoric part of the identity tensor :math:`I_{dev}` in Voigt notation.

    Notes
    -----
    The tensor is defined as:

    .. math::

        I_{dev} = \begin{bmatrix}
        \frac{2}{3} & -\frac{1}{3} & -\frac{1}{3} & 0 & 0 & 0 \\
        -\frac{1}{3} & \frac{2}{3} & -\frac{1}{3} & 0 & 0 & 0 \\
        -\frac{1}{3} & -\frac{1}{3} & \frac{2}{3} & 0 & 0 & 0 \\
        0 & 0 & 0 & 0.5 & 0 & 0 \\
        0 & 0 & 0 & 0 & 0.5 & 0 \\
        0 & 0 & 0 & 0 & 0 & 0.5
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Idev
        Idev = sim.Idev()
        print(Idev)
)pbdoc";

constexpr auto Ireal2 = R"pbdoc(
    Returns the fourth order identity tensor :math:`\widehat{I}` written in Voigt notation.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The fourth order identity tensor :math:`\widehat{I}` in Voigt notation.

    Notes
    -----
    The tensor is defined as:

    .. math::

        \widehat{I} = \begin{bmatrix}
        1 & 0 & 0 & 0 & 0 & 0 \\
        0 & 1 & 0 & 0 & 0 & 0 \\
        0 & 0 & 1 & 0 & 0 & 0 \\
        0 & 0 & 0 & 2 & 0 & 0 \\
        0 & 0 & 0 & 0 & 2 & 0 \\
        0 & 0 & 0 & 0 & 0 & 2
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Ireal2
        Ireal2 = sim.Ireal2()
        print(Ireal2)
)pbdoc";

constexpr auto Idev2 = R"pbdoc(
    Returns the deviatoric part of the identity tensor :math:`\widehat{I}_{dev}` written in Voigt notation.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The deviatoric part of the identity tensor :math:`\widehat{I}_{dev}` in Voigt notation.

    Notes
    -----
    The tensor is defined as:

    .. math::

        \widehat{I}_{dev} = \begin{bmatrix}
        \frac{2}{3} & -\frac{1}{3} & -\frac{1}{3} & 0 & 0 & 0 \\
        -\frac{1}{3} & \frac{2}{3} & -\frac{1}{3} & 0 & 0 & 0 \\
        -\frac{1}{3} & -\frac{1}{3} & \frac{2}{3} & 0 & 0 & 0 \\
        0 & 0 & 0 & 2 & 0 & 0 \\
        0 & 0 & 0 & 0 & 2 & 0 \\
        0 & 0 & 0 & 0 & 0 & 2
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Idev2
        Idev2 = sim.Idev2()
        print(Idev2)
)pbdoc";

constexpr auto Ith = R"pbdoc(
    Returns the expansion vector :math:`I_{th}`.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the vector is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The expansion vector :math:`I_{th}`.

    Notes
    -----
    The vector is defined as:

    .. math::

        I_{th} = \begin{bmatrix}
        1 \\
        1 \\
        1 \\
        0 \\
        0 \\
        0
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Ith
        Ith = sim.Ith()
        print(Ith)
)pbdoc";

constexpr auto Ir2 = R"pbdoc(
    Returns the operator from stress to strain in Voigt notation :math:`I_{r2}`.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the operator is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The operator :math:`I_{r2}` in Voigt notation.

    Notes
    -----
    The operator is defined as:

    .. math::

        I_{r2} = \begin{bmatrix}
        1 \\
        1 \\
        1 \\
        2 \\
        2 \\
        2
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Ir2
        Ir2 = sim.Ir2()
        print(Ir2)
)pbdoc";

constexpr auto Ir05 = R"pbdoc(
    Returns the operator from strain to stress in Voigt notation :math:`I_{r05}`.

    Parameters
    ----------
    copy : bool, optional
        If true, a copy of the operator is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The operator :math:`I_{r05}` in Voigt notation.

    Notes
    -----
    The operator is defined as:

    .. math::

        I_{r05} = \begin{bmatrix}
        1 \\
        1 \\
        1 \\
        0.5 \\
        0.5 \\
        0.5
        \end{bmatrix}

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for Ir05
        Ir05 = sim.Ir05()
        print(Ir05)
)pbdoc";

constexpr auto L_iso = R"pbdoc(
    Provides the elastic stiffness tensor for an isotropic material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the material properties (e.g., Lamé coefficients).
    conv : str
        A string specifying the convention used for the material properties. Possible values include:
        'Enu', 'nuE', 'Kmu', 'muK', 'KG', 'GK', 'lambdamu', 'mulambda', 'lambdaG', 'Glambda'.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 stiffness matrix in Voigt notation.

    Notes
    -----
    The stiffness tensor is computed based on the provided material properties and convention.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for L_iso
        props = np.array([210000, 0.3])
        L_iso = sim.L_iso(props, "Enu")
        print(L_iso)
)pbdoc";

constexpr auto M_iso = R"pbdoc(
    Provides the elastic compliance tensor for an isotropic material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the material properties (e.g., Lamé coefficients).
    conv : str
        A string specifying the convention used for the material properties. Possible values include:
        'Enu', 'nuE', 'Kmu', 'muK', 'KG', 'GK', 'lambdamu', 'mulambda', 'lambdaG', 'Glambda'.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 compliance matrix in Voigt notation.

    Notes
    -----
    The compliance tensor is computed based on the provided material properties and convention.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for M_iso
        props = np.array([210000, 0.3])    
        M_iso = sim.M_iso(props, "Enu")
        print(M_iso)
)pbdoc";

constexpr auto L_cubic = R"pbdoc(
    Provides the elastic stiffness tensor for a cubic material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the stiffness coefficients (C11, C12, C44).
    conv : str
        A string specifying the convention used for the material properties. Possible values include:
        'Cii'.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 stiffness matrix in Voigt notation.

    Notes
    -----
    The stiffness tensor is computed based on the provided stiffness coefficients and convention.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for L_cubic
        props_cubic = np.array([100000, 50000, 30000])
        L_cubic = sim.L_cubic(props_cubic, "Cii")
        print(L_cubic)
)pbdoc";

constexpr auto M_cubic = R"pbdoc(
    Provides the elastic compliance tensor for a cubic material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the stiffness coefficients (C11, C12, C44).
    conv : str
        A string specifying the convention used for the material properties. Possible values include:
        'Cii'.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 compliance matrix in Voigt notation.

    Notes
    -----
    The compliance tensor is computed based on the provided stiffness coefficients and convention.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for M_cubic
        props_cubic = np.array([100000, 50000, 30000])    
        M_cubic = sim.M_cubic(props_cubic, "Cii")
        print(M_cubic)
)pbdoc";

constexpr auto L_ortho = R"pbdoc(
    Provides the elastic stiffness tensor for an orthotropic material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the stiffness coefficients or material parameters.
    conv : str
        A string specifying the convention used for the material properties. Possible values include:
        'Cii', 'EnuG'.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 stiffness matrix in Voigt notation.

    Notes
    -----
    The stiffness tensor is computed based on the provided coefficients or material parameters and convention.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for L_ortho
        props_ortho = np.array([100000, 50000, 30000, 0.3, 0.3, 0.3, 40000, 40000, 40000])
        L_ortho = sim.L_ortho(props_ortho, "EnuG")
        print(L_ortho)
)pbdoc";

constexpr auto M_ortho = R"pbdoc(
    Provides the elastic compliance tensor for an orthotropic material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the stiffness coefficients or material parameters.
    conv : str
        A string specifying the convention used for the material properties. Possible values include:
        'Cii', 'EnuG'.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 compliance matrix in Voigt notation.

    Notes
    -----
    The compliance tensor is computed based on the provided coefficients or material parameters and convention.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for M_ortho
        props_ortho = np.array([100000, 50000, 30000, 0.3, 0.3, 0.3, 40000, 40000, 40000])    
        M_ortho = sim.M_ortho(props_ortho, "EnuG")
        print(M_ortho)
)pbdoc";

constexpr auto L_isotrans = R"pbdoc(
    Provides the elastic stiffness tensor for an isotropic transverse material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the material properties (e.g., EL, ET, nuTL, nuTT, GLT).
    axis : int
        The axis of symmetry.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 stiffness matrix in Voigt notation.

    Notes
    -----
    The stiffness tensor is computed based on the provided material properties and axis of symmetry.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for L_isotrans
        props_isotrans = np.array([210000, 70000, 0.3, 0.3, 50000])
        axis = 1
        L_isotrans = sim.L_isotrans(props_isotrans, axis)
        print(L_isotrans)
)pbdoc";

constexpr auto M_isotrans = R"pbdoc(
    Provides the elastic compliance tensor for an isotropic transverse material.

    Parameters
    ----------
    props : pybind11::array_t<double>
        A 1D array containing the material properties (e.g., EL, ET, nuTL, nuTT, GLT).
    axis : int
        The axis of symmetry.
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 compliance matrix in Voigt notation.

    Notes
    -----
    The compliance tensor is computed based on the provided material properties and axis of symmetry.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for M_isotrans
        props_isotrans = np.array([210000, 70000, 0.3, 0.3, 50000])
        axis = 1    
        M_isotrans = sim.M_isotrans(props_isotrans, axis)
        print(M_isotrans)
)pbdoc";

constexpr auto H_iso = R"pbdoc(
    Provides the viscous tensor for an isotropic material.

    Parameters
    ----------
    props_py : pybind11::array_t<double>
        A 1D array containing the viscous coefficients (bulk and shear).
    copy : bool, optional
        If true, a copy of the tensor is returned. Default is true.

    Returns
    -------
    pybind11::array_t<double>
        The 6x6 viscous matrix in Voigt notation.

    Notes
    -----
    The viscous tensor is computed based on the provided bulk and shear coefficients.

    Examples
    --------
    .. code-block:: python

        import numpy as np
        import simcoon as sim

        # Example for H_iso
        props_viscous = np.array([0.1, 0.05])
        H_iso = sim.H_iso(props_viscous)
        print(H_iso)
)pbdoc";

constexpr auto umat = R"pbdoc(
    Integrate a constitutive law over one increment at a batch of material points.

    This is the point-level entry used by finite-element couplers (fedoo).

    Parameters
    ----------
    umat_name : str
        5-letter model name (see the UMAT catalog).
    etot, Detot : numpy.ndarray, shape (6, N)
        Strain at the start of the increment and its increment (Voigt, engineering
        shear). Under finite strain: the corotational logarithmic strain.
    F0, F1 : numpy.ndarray, shape (3, 3, N)
        Deformation gradient at the start and the end of the increment. May be
        empty for a small-strain call.
    sigma : numpy.ndarray, shape (6, N)
        CAUCHY stress at the start of the increment.
    DR : numpy.ndarray, shape (3, 3, N)
        Rotation increment of the objective rate.
    props, statev, Wm : numpy.ndarray
        Material parameters, state variables and the accumulated work terms
        (Wm, Wm_r, Wm_ir, Wm_d).
    time, dtime : float
        Time at the start of the increment and its increment.
    temp : numpy.ndarray, optional
        Temperature at the start of the increment: one value shared by every
        point, or one per point.
    ndi : int
        Number of direct stress components (3, 2 or 1). With ndi < 3 the
        components absent from the (ndi, nshr) state are stress-free (truss,
        beam fibre, plane stress): the law runs 3D and their strain is solved
        at each point (a Newton), so the result is the 3D law at the strain
        that makes them stress-free, whatever the law, under the rate and the
        total forms (see condense for which stress is freed). The solved
        strain is written back into Detot, in place, once the batch has
        converged (Detot must be a writable float64 array), and the caller
        carries it with etot += Detot. Under finite strain this is required:
        F0 and F1 give the rotation (and under the rate form the kept
        stretches), the free stretches come from etot and etot + Detot. The
        tangent (and in umat_T dSdT, drdE, drdT) comes back condensed on the
        kept components, zero elsewhere: the box tangent
        (tangent_output='box'), or dS/dE under condense='material_face'.
    nshr : int, optional
        Number of shear stress components kept, in the order 12, 13, 23
        (Abaqus convention). Default: 3 for ndi = 3, 1 for ndi = 2 (plane
        stress), 0 for ndi = 1 (truss). Condensed states: (1, 0) truss,
        (1, 1) planar beam fibre (11, 12), (1, 2) beam fibre (11, 12, 13),
        (2, 1) plane stress, (2, 3) plane stress with transverse shears;
        any other ndi < 3 combination raises ValueError.
    n_threads : int
        Point-loop threads, at most (the calling thread included): 1 runs
        serially, 0 lets the runtime use the whole machine (GCD on macOS,
        OpenMP on Linux, one thread per hardware thread on Windows). Batches
        of 100 points or fewer always run serially.
    tangent_mode : int
        Operator returned as Lt: 0 none (the elastic L), 1 continuum, 2 algorithmic
        (default), the consistent operator of the integrator that ran.
    corate : int or str, optional
        Former name of ``kinematic_form``: the same value under either name.
        As an objective rate, it is the one the returned tangent is expressed
        in: 0 Jaumann, 1 Green-Naghdi, 2 XBM (logarithmic), 3 log_R (default),
        4 Truesdell, 5 log_F. Choosing the coupler's own rate here spares it a tangent
        conversion. Kernels fed the corotated strain (the small-strain and
        log-strain boxes, MODUL, HYPOO) are in-rate already: their tangent
        ignores it (the in-memory solver runs MODUL under 3 or the total form only), but Wm
        does not (see Notes). Any other value raises ValueError.
    work_correction : bool
        Apply the log-corate work correction to Wm (default True, see Notes).
        Pass False when the stresses, the strain increment and F0/F1 are not
        written in one basis -- e.g. a caller that runs the law in a frame
        following the material with DR = I while F stays in a fixed basis:
        Wm is then the kernel's own work, consistent in that frame.
    tangent_output : str
        Which tangent Lt holds (needs F1 unless 'box'):
        'box' (default), the Kirchhoff box d(tau_hat)/d(De) in the corate;
        'material', dS/dE (total Lagrangian);
        'spatial', the Cauchy Lie tangent dsigma/dD (updated Lagrangian).
        The conversion runs per point inside the parallel loop: the corate's
        box -> dS/dE map (the one the solver uses; for corates 0-3 it equals
        Lt_convert with DsigmaDe_JaumannDD_2_DSDE, DsigmaDe_GreenNaghdiDD_2_DSDE
        or DsigmaDe_2_DSDE; DTDH_2_DSDE under kinematic_form='total'), then DSDE_2_Dsigma_LieDD for 'spatial'. One call
        replaces umat plus one or two Lt_convert passes.
    start : bool, optional
        Whether this call initialises the material points. True re-initialises
        them: the reference temperature (statev[0] = temp), the stress, the
        internal variables and the work terms Wm are reset before integrating.
        None (default) infers it from time (time <= 1e-9),
        which re-initialises on EVERY call at time 0, e.g. each Newton
        correction of the first increment. A coupler that knows when a point is
        fresh should pass it explicitly: True on its initialisation call only,
        False otherwise. umat_T takes the same argument. A start call also
        raises the start warnings of the law (``sim.umat_start_warnings``) as
        ``RuntimeWarning``, once per distinct props column.
    kinematic_form : str or int, optional
        Kinematic form of the update, one value. An objective rate, by code
        (0 to 5) or by name ('jaumann', 'green_naghdi', 'logarithmic',
        'logarithmic_R', 'truesdell', 'logarithmic_F'): the rate form with
        that rate; the law works on ln V and the Kirchhoff stress tau.
        'rate' or None (default): the rate form with log_R.
        'total': the strain-space framework of Miehe, Apel and Lambrecht
        (2002); the law works on the material logarithmic strain ln U, a
        state function of F, and on the stress T dual to it. Pass
        etot = ln U(F0), Detot = ln U(F1) - ln U(F0), DR = I and both F; the
        box is then dT/dH, and the stress stays Cauchy in and out (T is
        converted at the two ends). No objective rate is involved.
    condense : str, optional
        Which face the stress-free condition frees when ndi < 3.
        'spatial_face' (default): the stress the law itself returns vanishes
        on the free components, tau_hat_C under the rate form, T_C under the
        total one, i.e. the face whose current normal is R e_3 (R the rotation
        of F), the frame that follows the point. Newton on the free components
        of the law's strain with its own tangent, box tangent out.
        'material_face': the second Piola-Kirchhoff stress S_C vanishes, i.e.
        the traction on the free material faces, whose current normal is
        F^-T e_3 (P N = 0: the shell normal, the truss sides). It is the
        pull-back of sigma n = 0, the same condition written on a fixed set of
        components. Newton on the Green-Lagrange E_C with dS/dE. It needs F0 and F1: the
        kept E_K and the rotation come from F1, the law is fed the increment
        of its own strain from F0 to the solved F1 (written back into Detot on
        all six components), and Lt is dS/dE condensed on the kept components
        (tangent_output='material'). The two coincide at small strain and when
        the free directions are principal (truss, plane stress of a material
        symmetric about the free planes). Otherwise 'spatial_face' leaves a
        compressive S_C of second order in the shears coupling kept and free
        directions (about -mu gamma^2 on S_33 of a shell under transverse
        shear gamma, lateral stresses of the order of the Poynting effect in
        beam torsion), first order for anisotropy axes tilted out of the free
        planes. Which face is free depends on the element. A plate or shell in
        plane stress (ndi=2): the top and bottom faces are material surfaces,
        'material_face' is the traction-free condition. A beam fibre
        (ndi=1, nshr=1 or 2): sigma_22 = sigma_33 = sigma_23 = 0 is a
        hypothesis on the section, not a free face (the kept 12, 13 shears
        load the lateral faces). The condition consistent with the beam
        kinematics frees the first Piola-Kirchhoff stress in the section
        frame Lambda, sym(Lambda^T P)_ab = 0: neither option. 'spatial_face'
        poses it in the frame R of F, the section frame only for a shear-free
        rod in extension and bending; transverse shear (Timoshenko,
        Simo-Reissner) and torsion off the axis tilt the section away from R
        by a first-order angle. The three agree to first order and differ at
        second order, the order the rigid-section hypothesis already neglects:
        'spatial_face' is the default for beams. 'spatial_face' is also the
        cheaper option: 'material_face' costs 1.3 to 2.9 times more per point
        and returns dS/dE; it pays for a shell under transverse shear.
    DT : numpy.ndarray, optional
        Temperature increment, shared or per point like temp (keyword only;
        needs temp). The kernel
        sees T = temp at the start and T + DT at the end of the increment, as
        umat_T does: thermal expansion and temperature-dependent properties
        follow the prescribed temperature. Zero when not given.
    ncp : str
        Complementarity function of the local Newton: 'fischer_burmeister'
        (default); 'min', the classic cutting-plane step on uncoupled rows
        with a Fischer-Burmeister fallback, about half the local iterations
        for isotropic or linear (Prager) kinematic hardening; 'active_set',
        the same step on coupled rows solved together. Read by MODUL and the
        legacy names it serves (refused under the cutting plane for an
        Armstrong-Frederick back stress), EPICP_closed, and the unified SMA
        laws under the closest point only (their default integrator). Any other law raises
        ValueError for a function other than the default. See the UMAT catalog.
    integrator : str
        Local integrator of the laws with a return mapping: 'default', the
        law's own (closest point for the unified SMA laws SMADI, SMADC, SMAAI,
        SMAAC, SMRDI, SMRDC, SMRAI, SMRAC, cutting plane for the others; the
        C++ solver and dispatch resolve it the same way), 'cutting_plane' or
        'closest_point' (backward Euler, a different discrete update, with its
        exact operator under tangent_mode=2). A row without a closest-point
        update (Tresca or Drucker in MODUL) keeps the cutting plane.

    Returns
    -------
    tuple
        (sigma, statev, Wm, Lt): the CAUCHY stress at the end of the increment,
        the updated state variables and work terms, and the tangent Lt, shape
        (6, 6, N).

    Notes
    -----
    Stress measures. Inside simcoon the finite-strain route carries the KIRCHHOFF
    stress tau: every native kernel takes and returns tau, and Wm is accumulated
    per reference volume on tau. The Cauchy stress is formed only at the
    boundaries, and this function is one of them: for a Kirchhoff kernel with F0
    and F1 given, sigma is multiplied by det(F0) on the way in and divided by
    det(F1) on the way out, so the caller always exchanges Cauchy. Without F0/F1
    (or with a degenerate F) no conversion is applied, which is exact at small
    strain. The external plugins (UMEXT, UMABA, UMANS) are not served here: they run
    through the solver (simcoon.solver.solve), small-strain route only.

    Wm is the work per reference volume. The kernel alone accumulates
    1/2 (tau_start + tau_end) : Detot on the strain increment it is handed,
    tau_start being the start stress passed in (sigma * det(F0)). Under the
    logarithmic corates (2, 3, 5), when F0 and F1 are given and differ, that
    is replaced by the stress power 1/2 (tau_lab + tau_end) : D dt, with
    D dt = sym(2 (F1 - F0)(F1 + F0)^-1) and tau_lab = sym(DR^-1 tau_start DR)
    the start stress brought back to the lab frame; the difference is added to
    Wm and Wm_r. With identical F0 and F1 (small-strain use), or with
    work_correction=False, there is no correction. The in-memory solver applies
    the same rule.

    With tangent_output='box', Lt is NOT rescaled to Cauchy: it is the
    Kirchhoff box tangent d(tau_hat)/d(De) in the requested corate, with no J.
    Rescaling it by 1/J would break Lt_convert, which consumes exactly this
    object.

    A kernel may request a step cut instead of integrating a too-large increment
    (the modular engine on a non-finite or runaway return mapping, the SMR* SMA
    and LLDM0 damage laws on a failed local iteration, a Python law raising
    simcoon.StepCut). The simcoon solver retries automatically; this batch entry
    cannot subdivide, so it raises simcoon.StepCut (a RuntimeError) carrying the
    smallest requested ``ratio``. The input arrays are untouched: discard the
    call and retry with a smaller increment. umat_T behaves the same way.
)pbdoc";

constexpr auto umat_T = R"pbdoc(
    Run a thermomechanical UMAT on a batch of material points.

    Parameters
    ----------
    umat_name : str
        Thermomechanical law: ELISO, ELIST, ELORT, EPICP, EPKCP, EPJCK, ZENER,
        ZENNK, PRONK, SMADI, SMADC, SMAAI, SMAAC, SMRDI, SMRDC, SMRAI or SMRAC.
    etot, Detot : numpy.ndarray
        Strain at the start of the increment and its increment, shape (6, N).
        Under finite strain: the log-strain pair of the chosen form (as umat).
    sigma : numpy.ndarray
        Stress at the start of the increment, shape (6, N); Cauchy under
        finite strain.
    DR : numpy.ndarray
        Rotation increment, shape (3, 3, N) (ignored by the total form).
    props, statev, Wm, Wt : numpy.ndarray
        Material parameters, state variables, mechanical work terms (4, N)
        and thermal work terms (3, N). The props start with the density and
        the heat capacity per mass at constant stress, [rho, c_p, ...] (the
        unified SMA laws: [rho, c_p^A, c_p^M, ...]); a start call raises
        ValueError unless they are positive.
    time, dtime : float
        Time at the start of the increment and its increment (zero accepted).
    T, DT : numpy.ndarray
        Absolute temperature (kelvin) at the start of the increment and its
        increment, one entry per point. T and T + DT must be positive: a start
        call raises ValueError otherwise, a later call raises StepCut (a trial
        state of the calling solver).
    ndi, nshr, n_threads, tangent_mode, start, condense, integrator, ncp
        As umat (ncp: read by MODUL and the legacy names it serves, and by the
        unified SMA laws under the closest point, their default). Under
        condense='material_face' (finite strain, ndi < 3) dSdE, dSdT and
        drdE are the material derivatives dS/dE, dS/dtheta and dr/dE, condensed
        on the kept components (tangent_output='material').
    F0, F1 : numpy.ndarray, optional
        Deformation gradients at the start and the end of the increment, shape
        (3, 3, N), keyword only. Given, the call is a finite-strain one, for
        every law, under kinematic_form 'rate' (log_R, corate 3, the default)
        or 'total' (ln U and its dual stress T, DR = I); other rates are
        refused. The kernels are secant in the strain they are fed, so each
        reads as a law in the log strain (alpha is a logarithmic expansion
        coefficient, rho the reference density). As umat, they run in the lab
        frame transported by DR: anisotropy axes are not convected. The stress
        stays Cauchy in and out.
    kinematic_form : str or int, optional
        'rate' (or 3) or 'total'; needs F0 and F1.
    tangent_output : str
        Which derivatives come back under finite strain (needs F0 and F1 unless
        'box'), as umat, for the stress and the heat alike:
        'box' (default), the derivatives with respect to the log-strain
        increment of the form, dSdT that of the Cauchy stress;
        'material' (total Lagrangian), dS/dE, dS/dtheta and dr/dE, at fixed F1;
        'spatial' (updated Lagrangian), the Cauchy Lie tangent dsigma/dD,
        dsigma/dtheta, and the heat per unit current volume: r/J, drdT/J and
        d(r/J)/dd = (F dr/dE F^T - r I)/J.
        'box' and 'material' keep the heat per unit reference volume. Under
        log_R the maps are the
        continuous ones (box strain R ln U R^T at fixed rotation), as umat's;
        the total form's are exact. Condensed states (ndi < 3) return 'box', or
        'material' under condense='material_face'.

    Returns
    -------
    tuple
        (sigma, statev, Wm, Wt, r, dSdE, dSdT, drdE, drdT). r is the heat of
        the increment per unit reference volume (MPa; per unit current volume
        under tangent_output='spatial'), storage included,

            r = Delta gamma - (T + DT) (eta_{n+1} - eta_n),

        with Delta gamma the dissipation added to Wm_d and eta the entropy
        (eta = rho c_p ln(T/T_init) + alpha : sigma + ...): dtime times the
        heat source. r = 0 is the adiabatic condition, at any dtime including
        zero. drdE (6, N) and drdT (N,) are its derivatives with respect to
        the strain increment and to DT; dSdE (6, 6, N) and dSdT (6, N) those of
        the stress. Under finite strain they are the derivatives tangent_output
        names (default 'box': dSdE and drdE with respect to the log-strain
        increment of the form, as umat's default tangent, dSdT the derivative
        of the Cauchy stress).
)pbdoc";

constexpr auto umat_start_warnings = R"pbdoc(
    Warnings a law raises on its props before the first increment, without running it.

    ``sim.umat`` and ``sim.umat_T`` raise them as ``RuntimeWarning`` on a start
    call, and ``sim.solver.solve`` at the beginning of a run: a host code that
    initialises its material points with ``start=True`` needs no knowledge of
    the law. This function returns the same messages for the callers that want
    them without a call to the law.

    Parameters
    ----------
    umat_name : str
        Name of the law.
    props : numpy.ndarray
        The props of the law.
    thermomechanical : bool, optional
        True for the props of the thermomechanical kernel (default is False).

    Returns
    -------
    list of str
        One message per warning; empty for a law without start check.

    Notes
    -----
    Checks served: the unified SMA laws (SMA*, SMR*) with \( C_M < C_A \),
    admissible below the Mises stress of ``sim.sma_dissipation_limit`` only.
)pbdoc";

} // namespace simcoon_docs