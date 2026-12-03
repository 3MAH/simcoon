"""Batch Lt_convert runs its points in parallel: it must match the point-by-point conversion,
for every converter, on distinct per-point data (a wrong slice or an index race shows)."""

import numpy as np
import pytest

import simcoon as sim

_KEYS = ["Dtau_LieDD_2_DSDE", "DtauDe_2_DSDE", "DtauDe_JaumannDD_2_DSDE",
         "Dsigma_LieDD_Dsigma_JaumannDD", "Dsigma_LieDD_Dsigma_GreenNaghdiDD",
         "Dsigma_LieDD_Dsigma_logarithmicDD", "DtauDe_GreenNaghdiDD_2_DSDE",
         "DSDE_2_Dsigma_GreenNaghdiDD", "DSDE_2_Dsigma_JaumannDD", "DSDE_2_Dsigma_LieDD",
         "DSDE_2_Dsigma_logarithmicDD", "DSDE_2_Dtau_LieDD", "DSDE_2_Dtau_JaumannDD",
         "DSDE_2_Dtau_GreenNaghdiDD", "DSDE_2_Dtau_logarithmicDD"]


def _batch(n, seed=3):
    rng = np.random.default_rng(seed)
    L = np.asarray(sim.L_iso([70000., 0.3], "Enu"))
    Lt = np.asfortranarray(L[:, :, None] * (1. + 0.1 * rng.random(n)))
    F = np.asfortranarray(np.eye(3)[:, :, None] + 0.05 * rng.standard_normal((3, 3, n)))
    stress = np.asfortranarray(100. * rng.standard_normal((6, n)))
    return Lt, F, stress


@pytest.mark.parametrize("key", _KEYS)
def test_batch_matches_single_points(key):
    n = 300                                   # past the parallel cutoff
    Lt, F, stress = _batch(n)
    batch = np.asarray(sim.Lt_convert(Lt, F, stress, key))
    for i in (0, 1, 149, n - 1):
        single = np.asarray(sim.Lt_convert(np.ascontiguousarray(Lt[:, :, i]),
                                           np.ascontiguousarray(F[:, :, i]),
                                           np.ascontiguousarray(stress[:, i]), key))
        np.testing.assert_allclose(batch[:, :, i], single, rtol=1e-12, atol=1e-9)


def test_batch_rejects_mismatched_point_counts():
    Lt, F, stress = _batch(10)
    with pytest.raises(ValueError, match="one entry per point"):
        sim.Lt_convert(Lt, np.asfortranarray(F[:, :, :9]), stress, "DtauDe_2_DSDE")


@pytest.mark.parametrize("n_threads", [1, 2, 0])
def test_batch_is_the_same_for_any_thread_count(n_threads):
    Lt, F, stress = _batch(500)
    ref = np.asarray(sim.Lt_convert(Lt, F, stress, "DtauDe_2_DSDE", n_threads=4))
    out = np.asarray(sim.Lt_convert(Lt, F, stress, "DtauDe_2_DSDE", n_threads=n_threads))
    np.testing.assert_array_equal(out, ref)
