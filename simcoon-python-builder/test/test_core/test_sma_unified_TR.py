"""Shape-memory path (cool at zero stress below Mf, load the martensite, unload, heat above Af)
for SMRDI / SMRAI against SMADI. Guards the zero-stress active set of umat_sma_unified_TR and
the magnitude normalisation of the convergence measure of the SMA kernels (see the notes in
unified_TR.hpp and unified_T.hpp).
"""

import time

import numpy as np
import pytest

import simcoon as sim
from simcoon.solver import Block, StepMeca

# SMADI block (28 props): flagT, E_A, E_M, nu_A, nu_M, alpha_A, alpha_M, Hmin, Hmax, k1, sigmacrit,
# C_A, C_M, Ms0, Mf0, As0, Af0, n1..n4, sigmacaliber, prager_b, prager_n, c/p0/n/alpha_lambda
SMADI = [0, 70000.0, 70000.0, 0.3, 0.3, 1e-6, 1e-6, 0.0, 0.05, 0.021, 0.0, 6.0, 5.0,
         293.15, 273.15, 313.15, 333.15, 0.2, 0.2, 0.2, 0.2, 300.0, 1.4, 2.0,
         1e-6, 1e-3, 1.0, 1e8]
DFA_ISO = [0.5, 0.5, 0.5, 1.5, 1.5, 1.5, 0.0]  # F, G, H, L, M, N, K: von Mises operator
TR_VARIANTS = [("SMRDI", []), ("SMRAI", DFA_ISO)]
T_START, T_COLD, T_HOT = 353.15, 253.15, 373.15  # above Af, below Mf, above Af
EPS_MAX = 0.04
# C_M < C_A: the law is admissible below sma_dissipation_limit (1212 MPa here). The martensite
# loaded without reorientation stays elastic, so its strain is kept under that stress.
EPS_ELASTIC = 0.017
I_XI = 1


def reo(y_reo, h_reo=5000.0):
    return [y_reo, h_reo, 0.05, 1e-6, 1e-3, 1.0, 1e8]


def shape_memory_cycle(ninc=100, eps=EPS_MAX):
    free = ["stress"] * 6
    uni = ["strain"] + ["stress"] * 5
    zero = [0.0] * 6
    return [Block(steps=[
        StepMeca(control=free, value=zero, time=1.0, ninc=ninc, T_final=T_COLD, Dn_mini=0.01),
        StepMeca(control=uni, value=[eps, 0, 0, 0, 0, 0], time=1.0, ninc=ninc, Dn_mini=0.01),
        StepMeca(control=free, value=zero, time=1.0, ninc=ninc, Dn_mini=0.01),
        StepMeca(control=free, value=zero, time=1.0, ninc=2 * ninc, T_final=T_HOT, Dn_mini=0.01),
    ])]


def solve(name, props, nstatev, eps=EPS_MAX):
    t0 = time.perf_counter()
    res = sim.solver.solve(shape_memory_cycle(eps=eps), name, np.asarray(props, dtype=float), nstatev,
                           T_init=T_START, corate=3)
    elapsed = time.perf_counter() - t0
    assert res.status == 0
    assert np.isfinite(res["Stress"]).all()
    return res, elapsed


@pytest.fixture(scope="module")
def smadi():
    """Transformation-only reference, and the healthy wall-clock of this path on this machine."""
    return solve("SMADI", SMADI, 17, eps=EPS_ELASTIC)


def assert_no_crawl(elapsed, reference):
    # the regression was a ~100x slowdown (step cuts at the minimal sub-increment)
    assert elapsed < max(5.0 * reference, 2.0), "the solver crawled"


@pytest.mark.parametrize("name, extra", TR_VARIANTS)
def test_zero_stress_thermal_steps(name, extra, smadi):
    """Reorientation active: cooling at exactly zero stress, then the full shape-memory effect."""
    res, elapsed = solve(name, SMADI + extra + reo(200.0), 30)
    assert_no_crawl(elapsed, smadi[1])
    t, xi, e11 = res["Time"], res["Statev"][I_XI], res["Strain"][0]
    cooled = np.argmax(t >= 1.0) - 1
    assert xi[cooled] > 0.99 and abs(e11[cooled]) < 2e-4          # self-accommodated martensite
    assert e11[np.argmax(t >= 3.0) - 1] > 0.5 * EPS_MAX            # strain kept after unloading
    assert abs(e11[-1]) < 1e-4 and xi[-1] < 1e-3                  # recovered on heating


@pytest.mark.parametrize("name, extra", TR_VARIANTS)
def test_reorientation_off_loads_martensite_like_smadi(name, extra, smadi):
    """Y_Reo out of reach: the cooled martensite loads elastically, as SMADI does, up to the
    edge of the admissible range, where Y0t + D Hcur Mises(sigma) comes close to zero."""
    ref, t_ref = smadi
    res, elapsed = solve(name, SMADI + extra + reo(1e10), 30, eps=EPS_ELASTIC)
    assert_no_crawl(elapsed, t_ref)
    limit = sim.sma_dissipation_limit(name, np.asarray(SMADI + extra + reo(1e10), dtype=float))
    assert 0.95 * limit["sigma_limit"] < res["Stress"][0].max() < limit["sigma_limit"]
    np.testing.assert_allclose(res["Stress"], ref["Stress"], rtol=0, atol=0.5)
    np.testing.assert_allclose(res["Statev"][I_XI], ref["Statev"][I_XI], rtol=0, atol=1e-4)


@pytest.mark.parametrize("name, props, nstatev", [
    ("SMADI", SMADI, 17), ("SMRDI", SMADI + reo(1e10), 30), ("SMRAI", SMADI + DFA_ISO + reo(1e10), 30)])
def test_saturated_martensite_stops_beyond_the_admissible_stress(name, props, nstatev):
    """Beyond the limit the transformation lines have crossed whatever xi: the bound penalty lets
    xi creep at saturation (about 3e-7 per increment), which counts as an active transformation
    under a negative threshold and stops the computation, by design."""
    with pytest.raises(RuntimeError, match="negative dissipation of the forward transformation"):
        sim.solver.solve(shape_memory_cycle(), name, np.asarray(props, dtype=float), nstatev,
                         T_init=T_START, corate=3)


@pytest.mark.parametrize("name, extra", TR_VARIANTS)
@pytest.mark.parametrize("y_reo", [100.0, 70.0, 30.0])
def test_superelastic_unloading_with_low_reorientation_limit(name, extra, y_reo):
    """Above Af with a low Y_Reo, the reverse reorientation surface is reached while the reverse
    transformation is running: both mechanisms are active together and their local Jacobian is
    not symmetric. The stress-controlled unloading must follow, and the superelastic loop close
    (regression: transposed multiplier elimination in assemble_continuum_tangent)."""
    free = ["stress"] * 6
    uni = ["strain"] + ["stress"] * 5
    blocks = [Block(steps=[
        StepMeca(control=uni, value=[EPS_MAX, 0, 0, 0, 0, 0], time=1.0, ninc=200, Dn_mini=0.01),
        StepMeca(control=free, value=[0.0] * 6, time=1.0, ninc=200, Dn_mini=0.01),
    ])]
    res = sim.solver.solve(blocks, name, np.asarray(SMADI + extra + reo(y_reo), dtype=float), 30,
                           T_init=T_START, corate=3)
    assert res.status == 0
    assert res["Time"][-1] == pytest.approx(2.0)
    assert res["Statev"][I_XI].max() > 0.5       # the transformation did take place
    assert res["Statev"][I_XI][-1] < 1e-3        # and reversed completely
    assert abs(res["Strain"][0][-1]) < 1e-4      # the loop closes


@pytest.mark.parametrize("integrator", ["cutting_plane", "closest_point"])
@pytest.mark.parametrize("name, extra", TR_VARIANTS)
def test_no_reorientation_without_martensite(name, extra, integrator):
    """Reorientation acts on martensite only. Above Af, a stress over Y_Reo but under the
    transformation stress leaves the austenite untransformed: the back strain
    v^re and the reorientation multiplier p^TR must stay at zero. Without the activation
    g(xi) = 1 - exp(-xi/xi_c) of the criterion, v^re flowed in the austenite and reached its
    saturation before any transformation, where the stiff saturation penalty made the local
    solve fail."""
    props = np.asarray(SMADI + extra + reo(30.0), dtype=float)
    uni = ["strain"] + ["stress"] * 5
    blocks = [Block(steps=[StepMeca(control=uni, value=[0.0025, 0, 0, 0, 0, 0], time=1.0, ninc=20)])]
    res = sim.solver.solve(blocks, name, props, 30, T_init=T_START, corate=3, integrator=integrator)
    assert res.status == 0
    assert sim.Mises_stress(res["Stress"][:, -1]) > 100.0  # well above Y_Reo = 30 MPa
    assert res["Statev"][I_XI].max() < 1e-3  # still austenite
    np.testing.assert_allclose(res["Statev"][18:24], 0.0, atol=1e-12)  # v^re
    assert res["Statev"][17].max() - res["Statev"][17, 0] < 1e-12  # p^TR


# superelastic loading through the onset of the transformation, reorientation active (Y_Reo = 30 MPa)
SMRDI_SUPER = SMADI + reo(30.0)


def _umat_smrdi(props, integrator, e, de, s, sv, start=False):
    E3 = np.zeros((3, 3, 0))
    s1, sv1, _, Lt = sim.umat("SMRDI", e.reshape(6, 1), de.reshape(6, 1), E3, E3, s.reshape(6, 1),
                              np.eye(3).reshape(3, 3, 1), np.asarray(props, dtype=float),
                              sv.reshape(-1, 1), 0.0, 0.05, np.zeros((4, 1)), temp=np.array([T_START]),
                              n_threads=1, tangent_mode=2, start=start, integrator=integrator)
    return s1[:, 0].copy(), sv1[:, 0].copy(), np.asarray(Lt)[..., 0].copy()


def test_reorientation_activation_tangent_is_consistent():
    """The activation g(xi) is implicit in xi: the algorithmic tangent carries its coupling
    K(2,F) = g' Prager, K(2,R) = -g' Prager. Checked against central differences on increments
    that cross the onset of the martensite, where g' = 1/xi_c is largest. Closest point only: the
    cutting-plane tangent of the transformation is approximate (about 2 %, reorientation or not)."""
    integrator = "closest_point"
    e, s, sv = np.zeros(6), np.zeros(6), np.zeros(30)
    s, sv, _ = _umat_smrdi(SMRDI_SUPER, integrator, e, np.zeros(6), s, sv, start=True)
    direction = np.array([1.0, -0.4, -0.4, 0.3, 0.0, 0.0])
    worst, xi_seen = 0.0, []
    for _ in range(40):
        de = 2.5e-4*direction
        s1, sv1, Lt = _umat_smrdi(SMRDI_SUPER, integrator, e, de, s, sv)
        if 0.0 < sv1[I_XI] < 0.2:
            h = 1e-8
            Lfd = np.zeros((6, 6))
            for j in range(6):
                dp, dm = de.copy(), de.copy()
                dp[j] += h
                dm[j] -= h
                Lfd[:, j] = (_umat_smrdi(SMRDI_SUPER, integrator, e, dp, s, sv)[0]
                             - _umat_smrdi(SMRDI_SUPER, integrator, e, dm, s, sv)[0])/(2*h)
            worst = max(worst, np.linalg.norm(Lt - Lfd)/np.linalg.norm(Lfd))
            xi_seen.append(sv1[I_XI])
        e, s, sv = e + de, s1, sv1
    assert xi_seen, "the path must cross the onset of the transformation"
    assert np.abs(sv[18:24]).max() > 0.0  # the reorientation is active on the path
    assert worst < 1e-5


@pytest.mark.parametrize("integrator", ["cutting_plane", "closest_point"])
def test_reorientation_activation_fraction_is_an_optional_prop(integrator):
    """xi_c is read after the reorientation props, 0.05 when absent; it must be positive."""
    uni = ["strain"] + ["stress"]*5
    blocks = [Block(steps=[StepMeca(control=uni, value=[0.02, 0, 0, 0, 0, 0], time=1.0, ninc=100)])]

    def run(props):
        return sim.solver.solve(blocks, "SMRDI", np.asarray(props, dtype=float), 30, T_init=T_START,
                                corate=3, integrator=integrator)

    default, explicit, slow = run(SMRDI_SUPER), run(SMRDI_SUPER + [0.05]), run(SMRDI_SUPER + [0.2])
    assert default.status == explicit.status == slow.status == 0
    np.testing.assert_allclose(explicit["Stress"], default["Stress"], rtol=0, atol=1e-10)
    np.testing.assert_allclose(explicit["Statev"], default["Statev"], rtol=0, atol=1e-12)
    # a larger xi_c delays the reorientation: less back strain at the same loading
    assert np.linalg.norm(slow["Statev"][18:24, -1]) < np.linalg.norm(default["Statev"][18:24, -1])
    with pytest.raises(Exception, match="activation fraction"):
        run(SMRDI_SUPER + [0.0])
