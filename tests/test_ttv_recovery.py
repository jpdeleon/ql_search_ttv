import json
import subprocess

import numpy as np
import pandas as pd
import pytest

from ttvsurvey import ql_inject, ttv_recovery
from ttvsurvey.injection import InjectionSpec, injected_times


def _hosts():
    return pd.DataFrame({
        "tic_id": ["1", "2", "3"], "sector": [4, 5, 6], "variability_bin": [0, 1, 2],
        "noise": [1e-3, 2e-3, 3e-3], "cadence": [2 / 1440] * 3, "start": [100.0, 200.0, 300.0],
        "variability_ppt": [1.0, 5.0, 20.0],
    })


class _Flux:
    def __init__(self, value):
        self.value = value


class _LC:
    def __init__(self, time, flux):
        self.time, self.flux = _Flux(time), flux

    def copy(self):
        return _LC(self.time.value.copy(), self.flux)


class _Quantity(np.ndarray):
    @property
    def value(self):
        return np.asarray(self)

    unit = 1.0


def test_injected_light_curve_is_a_copy_with_transits():
    time = np.arange(0.0, 10.0, 0.01)
    flux = (np.full(time.size, 100.0)).view(_Quantity)
    lc = _LC(time, flux)

    out = ql_inject.injected_lc(lc, InjectionSpec(period=3.0, t0=1.0, duration=0.1, depth=0.01))

    assert np.min(out.flux) == pytest.approx(99.0)
    assert np.all(lc.flux == 100.0)


def test_depth_gives_the_requested_per_transit_snr():
    depth = ttv_recovery.depth_for_snr(10.0, noise=1e-3, duration=0.1, cadence=0.001)

    assert depth * np.sqrt(100) / 1e-3 == pytest.approx(10.0)


def test_grid_is_reproducible_and_covers_every_cell():
    first = ttv_recovery.trials(_hosts())
    again = ttv_recovery.trials(_hosts())

    pd.testing.assert_frame_equal(first, again)
    per_star = len(ttv_recovery.SNR_LEVELS) * (
        ttv_recovery.N_CONSTANT
        + len(ttv_recovery.AMPLITUDES_MIN) * len(ttv_recovery.SUPER_PERIODS))
    assert len(first) == 3 * per_star and first.trial_id.is_unique
    assert first.period.between(*ttv_recovery.PERIOD_RANGE).all()
    assert ((first.t0 - first.start) < first.period).all()


def test_pilot_is_a_small_subset_of_the_grid():
    grid = ttv_recovery.trials(_hosts())

    pilot = ttv_recovery.pilot_subset(grid)

    assert len(pilot) == 18 and set(pilot.trial_id) <= set(grid.trial_id)
    assert set(pilot.variability_bin) == {0, 1, 2}


def test_command_runs_ql_through_the_injection_wrapper(tmp_path):
    row = ttv_recovery.trials(_hosts()).iloc[0].to_dict()

    cmd = ttv_recovery.command(row, tmp_path)

    assert cmd[1:4] == ["-m", "ttvsurvey.ql_inject", str(tmp_path / "spec.json")]
    assert cmd[4] == "run" and "--ttv-null" in cmd and "--custom-ephem" not in cmd


def test_run_writes_the_spec_and_skips_finished_trials(tmp_path):
    seen = []

    def runner(cmd, **kwargs):
        seen.append(kwargs["env"]["PYTHONPATH"])
        folder = tmp_path / cmd[3].split("/")[-2]
        (folder / "x_tls.h5").write_text("")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    grid = ttv_recovery.trials(_hosts()).head(2)
    ttv_recovery.run(grid, tmp_path, runner=runner)
    ttv_recovery.run(grid, tmp_path, runner=runner)

    assert len(seen) == 2
    spec = json.loads((tmp_path / grid.trial_id.iloc[0] / "spec.json").read_text())
    assert spec["depth"] == pytest.approx(grid.depth.iloc[0])


def _trial(**kw):
    return {"period": 3.0, "t0": 101.0, "duration": 0.1, "depth": 0.01, "amplitude_min": 14.4,
            "super_period": 10.0, "phase": 0.3, **kw}


def test_score_compares_measured_times_with_the_injected_ones():
    trial = _trial()
    time = np.arange(100.0, 127.0, 0.01)
    truth = injected_times(time, ttv_recovery.spec_from(trial))
    errs = np.full(truth.size, 0.002)
    data = {"period": 3.0, "T0": 101.0, "ttv_tcs": truth + errs, "ttv_tc_errs": errs}

    score = ttv_recovery.score(trial, data, time)

    assert score["found"] and score["n_matched"] == truth.size
    assert score["pull_rms"] == pytest.approx(1.0, rel=1e-3)


def test_score_rejects_a_different_period():
    score = ttv_recovery.score(_trial(), {"period": 4.1, "T0": 101.0}, np.arange(100.0, 127.0))

    assert not score["found"] and np.isnan(score["pull_rms"])


def test_run_repeats_a_trial_whose_injection_changed(tmp_path):
    seen = []

    def runner(cmd, **kwargs):
        seen.append(cmd)
        (tmp_path / cmd[3].split("/")[-2] / "x_tls.h5").write_text("")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    grid = ttv_recovery.trials(_hosts()).head(1)
    ttv_recovery.run(grid, tmp_path, runner=runner)
    ttv_recovery.run(grid.assign(depth=grid.depth * 2), tmp_path, runner=runner)

    assert len(seen) == 2


def test_a_retry_clears_the_figures_of_a_crashed_attempt(tmp_path):
    grid = ttv_recovery.trials(_hosts()).head(1)
    folder = tmp_path / grid.trial_id.iloc[0]
    folder.mkdir()
    (folder / "crashed.png").write_text("")

    ttv_recovery.run(grid, tmp_path,
                     runner=lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, "", ""))

    assert not (folder / "crashed.png").exists()
