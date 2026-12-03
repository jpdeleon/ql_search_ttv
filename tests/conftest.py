import numpy as np
import pandas as pd
import pytest

from ttvsurvey import lightcurves as lcm
from ttvsurvey.injection import InjectionSpec, inject

PERIOD, T0, DURATION = 3.0, 1500.5, 0.12


def synthetic_lc(amplitude: float = 0.02, seed: int = 1) -> lcm.LightCurve:
    """Two 27-day sectors with a 1% transit whose timing oscillates."""
    cadence = 10 / 1440
    first = np.arange(1500.0, 1527.0, cadence)
    time = np.concatenate([first, first + 200.0])
    rng = np.random.default_rng(seed)
    flux = 1 + rng.normal(0, 5e-4, time.size)
    flux = inject(time, flux, InjectionSpec(PERIOD, T0, DURATION, 0.01, amplitude, 17.0))
    sector = np.where(time < 1600, 1, 2)
    meta = {
        "tic_id": 1, "author": "SPOC", "sectors": [1, 2],
        "cadence_s": {1: 600, 2: 600}, "quality_mask": "default",
    }
    return lcm.LightCurve(time, flux, sector, np.array([1510.0]), meta)


def signal_row(planet_id: str = "TOI-1.01", tic: str = "1", **extra) -> dict:
    return {
        "planet_id": planet_id, "tic_id": tic, "period": PERIOD,
        "t0_bjd": T0 + 2457000.0, "duration_h": DURATION * 24, **extra,
    }


@pytest.fixture
def fake_fetch(monkeypatch):
    """Replace network light-curve access: SPOC and QLP exist, others do not."""
    from dataclasses import replace

    def fetch(tic, author="SPOC", cache=None):
        if author == "TESS-SPOC" or tic == 999:
            return None
        lc = synthetic_lc(seed=1 if author == "SPOC" else 2)
        return replace(lc, meta={**lc.meta, "author": author})

    monkeypatch.setattr(lcm, "fetch", fetch)
    return fetch


@pytest.fixture
def inventory_row():
    return pd.Series(signal_row())
