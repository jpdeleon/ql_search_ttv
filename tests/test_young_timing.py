import numpy as np
import pytest

from ttvsurvey import lightcurves as lcm
from ttvsurvey.timing import Ephem
from ttvsurvey.young_timing import refine, sector_depths

PERIOD, T0, DURATION, DEPTH = 3.0123, 1000.7, 0.1, 0.004


def two_sectors() -> lcm.LightCurve:
    """Box transits in two sectors a year apart, with white noise."""
    time = np.concatenate([np.arange(1000, 1025, 0.007), np.arange(1360, 1385, 0.007)])
    phase = (time - T0 + PERIOD / 2) % PERIOD - PERIOD / 2
    noise = np.random.default_rng(1).normal(0, 3e-4, time.size)
    flux = 1 - DEPTH * (np.abs(phase) < DURATION / 2) + noise
    sector = np.where(time < 1200, 1, 14)
    return lcm.LightCurve(time, flux, sector, np.array([]), {})


def test_refine_recovers_the_period_from_a_nearby_start():
    start = Ephem(PERIOD * 1.003, T0, DURATION)

    found = refine(two_sectors(), start)

    assert found.period == pytest.approx(PERIOD, rel=5e-5)
    offset = (found.t0 - T0 + PERIOD / 2) % PERIOD - PERIOD / 2
    assert abs(offset) < 0.02


def test_sector_depths_reports_each_sector():
    lc = two_sectors()

    depths = sector_depths(lc, lc.flux, Ephem(PERIOD, T0, DURATION))

    assert list(depths.sector) == [1, 14]
    assert depths.depth_ppt.to_numpy() == pytest.approx([4.0, 4.0], abs=0.2)
