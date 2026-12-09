import numpy as np
import pytest

from ttvsurvey.sector_robustness import METHODS, flattened, gp_trend
from ttvsurvey.timing import Ephem


def test_masked_gp_matches_dense_conditional_mean():
    t = np.array([0., 0.03, 0.08, 0.11, 0.2, 0.35])
    flux = np.array([1., 1.001, 0.98, 1.002, 1.004, 1.001])
    err = np.linspace(0.0009, 0.0011, len(t))
    use = np.array([True, True, False, True, True, True])
    scale = 0.1
    mu = np.median(flux[use])
    sigma = max(np.median(err[use]), 1.4826 * np.median(abs(flux[use] - mu)))
    cov = sigma**2 * np.exp(-abs(t[:, None] - t) / scale)
    expected = mu + cov[:, use] @ np.linalg.solve(
        cov[np.ix_(use, use)] + np.diag(err[use]**2), flux[use] - mu)
    np.testing.assert_allclose(gp_trend(t, flux, err, use, scale), expected, atol=1e-12)


@pytest.mark.parametrize("method", METHODS)
def test_masked_transit_depth_is_preserved_across_gapped_baselines(method):
    t = np.r_[np.arange(0, 1, 0.005), np.arange(2, 3, 0.005)]
    baseline = np.where(t < 1, 1., 1.02)
    flux = baseline.copy()
    inside = abs((t - 0.5 + 0.5) % 1 - 0.5) < 0.025
    flux[inside] *= 0.97
    flat = flattened(t, flux, np.full(len(t), 0.001), Ephem(1, 0.5, 0.06), method, 0.4)
    np.testing.assert_allclose(flat[inside], 0.97, atol=1e-7)
