#pragma once

namespace simcoon_docs {

constexpr auto sma_dissipation_limit = R"pbdoc(
    Admissible stress range of a unified SMA law (SMA*, SMR*), read from its props.

    Parameters
    ----------
    umat_name : str
        SMADI, SMADC, SMAAI, SMAAC, SMRDI, SMRDC, SMRAI or SMRAC.
    props : pybind11::array_t<double>
        The props of the law.
    thermomechanical : bool, optional
        True for the props of the thermomechanical kernels, which start with
        rho, c_pA, c_pM (default is False).

    Returns
    -------
    dict
        ``D``: stress sensitivity of the transformation threshold, negative when
        \( C_M < C_A \); ``Y0t``: threshold at zero stress; ``sigma_limit``: Mises
        stress \( \sigma^* \) beyond which the dissipation is negative (``inf``
        when \( D \geq 0 \)).

    Notes
    -----
    The forward transformation dissipates \( Y^t_F \Delta\xi^F \) with

    .. math::

        Y^t_F = Y_0^t + D\,H_{cur}(\bar\sigma)\,\bar\sigma

    When \( C_M < C_A \) the forward and reverse transformation lines of the
    phase diagram cross at high stress: \( D < 0 \) and \( Y^t_F \) vanishes at
    \( \sigma^* \). The kernels stop the computation (``RuntimeError``) when an
    active transformation reaches a non-positive threshold; call this function
    once per material to know the limit beforehand.

    Examples
    --------
    .. code-block:: python

        import simcoon as sim

        lim = sim.sma_dissipation_limit("SMADI", props)
        if lim["D"] < 0.0:
            print("admissible below", lim["sigma_limit"], "MPa")
)pbdoc";

} // namespace simcoon_docs
