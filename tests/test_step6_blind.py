"""Step 6: blind period search of the same injections used for timing."""

import numpy as np
import pandas as pd
import pytest
from conftest import synthetic_lc

from ttvsurvey import step_blind
from ttvsurvey.step_injection import trial_specs


def test_trial_specs_are_reproducible_and_cover_the_grid():
    first = list(trial_specs(1500.0, np.random.default_rng([0, 3])))
    again = list(trial_specs(1500.0, np.random.default_rng([0, 3])))

    assert len(first) == 36
    assert first == again


def test_search_period_finds_an_injected_transit():
    lc = synthetic_lc(amplitude=0.0)

    period, sde = step_blind.search_period(lc.time, lc.flux, period_max=5.0)

    assert period == pytest.approx(3.0, rel=0.01)
    assert sde > 7


def test_summarize_blind_joins_timing_outcomes():
    keys = {"tic_id": ["1", "1"], "period": [3.0, 6.0], "depth": [0.01, 0.01],
            "amplitude_min": [0.0, 0.0], "draw": [0, 0]}
    blind = pd.DataFrame({**keys, "period_class": ["P", "mismatch"], "sde": [20.0, 30.0],
                          "status": "ok"})
    timing = pd.DataFrame({**keys, "planet_route_vetted": [True, True],
                           "visit_route": [False, False], "status": "ok"})

    out = step_blind.summarize_blind(blind, timing)

    assert out.set_index("period").blind_recovered.to_dict() == {3.0: 1, 6.0: 0}
    assert out.set_index("period").end_to_end.to_dict() == {3.0: 1, 6.0: 0}
