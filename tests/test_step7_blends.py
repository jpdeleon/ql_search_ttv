"""Step 7: eclipsing-binary and blend checks, and trial accounting."""

import json

import numpy as np
import pandas as pd
import pytest
from conftest import signal_row

from ttvsurvey import step_blends
from ttvsurvey.blends import centroid_offset, odd_even, secondary_depth, trial_account

PERIOD, T0, DURATION = 3.0, 1.0, 0.1


def _light_curve(odd=0.01, even=0.01, secondary=0.0, noise=1e-4):
    time = np.arange(0.0, 90.0, 0.002)
    flux = 1.0 + np.random.default_rng(1).normal(0, noise, time.size)
    epoch = np.round((time - T0) / PERIOD).astype(int)
    primary = np.abs(time - T0 - epoch * PERIOD) < DURATION / 2
    flux[primary & (epoch % 2 == 0)] -= even
    flux[primary & (epoch % 2 == 1)] -= odd
    phase = (time - T0) % PERIOD
    flux[np.abs(phase - PERIOD / 2) < DURATION / 2] -= secondary
    return time, flux


def test_odd_even_separates_alternating_depths():
    same = odd_even(*_light_curve(), PERIOD, T0, DURATION)
    differ = odd_even(*_light_curve(odd=0.012), PERIOD, T0, DURATION)

    assert same["odd_even_sigma"] < 3
    assert differ["odd_even_sigma"] > 10
    assert differ["depth_odd"] == pytest.approx(0.012, abs=3e-4)


def test_secondary_depth_is_found_at_phase_half():
    quiet = secondary_depth(*_light_curve(), PERIOD, T0, DURATION)
    eclipsing = secondary_depth(*_light_curve(secondary=0.002), PERIOD, T0, DURATION)

    assert abs(quiet["secondary_sigma"]) < 4
    assert eclipsing["secondary_sigma"] > 10


def test_checks_are_unknown_without_in_transit_data():
    time = np.linspace(0, 0.2, 50)

    out = odd_even(time, np.ones(50), PERIOD, T0, DURATION)

    assert np.isnan(out["odd_even_sigma"])


def _cube(source_x):
    yy, xx = np.mgrid[0:11, 0:11]
    star = lambda x: 1000 * np.exp(-((xx - x) ** 2 + (yy - 5) ** 2) / 2)
    cube = np.repeat((star(5.0) + star(source_x) + 50)[None], 40, axis=0)
    in_transit = np.zeros(40, bool)
    in_transit[10:20] = True
    cube[in_transit] -= 0.01 * star(source_x)
    return cube, in_transit, ~in_transit


def test_centroid_offset_locates_the_dimming_pixel():
    on_target = centroid_offset(*_cube(5.0), target=(5.0, 5.0))
    on_neighbour = centroid_offset(*_cube(8.0), target=(5.0, 5.0))

    assert on_target < 0.2
    assert on_neighbour == pytest.approx(3.0, abs=0.3)


def test_centroid_offset_is_unknown_without_both_states():
    cube, in_transit, out = _cube(5.0)

    assert np.isnan(centroid_offset(cube, in_transit & False, out, (5.0, 5.0)))


def test_trial_account_counts_every_test_and_expected_false_alarms():
    out = trial_account(
        n_planet_tests=90, n_visit_tests=80, planet_rate=0.01, visit_rate=0.02, alpha=1e-3
    )

    assert out["n_trials"] == 170
    assert out["expected_false_alarms_empirical"] == pytest.approx(2.5)
    assert out["bonferroni_alpha"] == pytest.approx(1e-3 / 170)


def test_run_writes_checks_and_accounting_and_records_failures(
    fake_fetch, tmp_path, monkeypatch
):
    pd.DataFrame([signal_row(), signal_row(planet_id="bad", tic_id="x")]).assign(
        ra=10.0, dec=0.0
    ).to_csv(tmp_path / "review_table.csv", index=False)
    pd.DataFrame({"pvalue": [0.5, None], "local_visit_pvalue": [0.2, 0.1]}).to_csv(
        tmp_path / "discovery_timing.csv", index=False
    )
    pd.DataFrame(
        {"amplitude_min": [0, 0], "status": "ok", "planet_route": [False, True],
         "visit_route": [False, False]}
    ).to_csv(tmp_path / "injection_trials.csv", index=False)
    monkeypatch.setattr(step_blends, "RESULTS_DIR", tmp_path)
    monkeypatch.setattr(step_blends, "_pixel_files", lambda tic: [])

    step_blends.run()

    checks = pd.read_csv(tmp_path / "blend_checks.csv")
    assert checks.status.tolist() == ["ok", "failed: ValueError"]
    assert json.loads((tmp_path / "trial_accounting.json").read_text())["n_trials"] == 3
