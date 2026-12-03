"""Step 6: light curves, timing, injections and false-alarm counts."""

import types

import numpy as np
import pandas as pd
import pytest
from conftest import signal_row, synthetic_lc

from ttvsurvey import lightcurves as lcm
from ttvsurvey import step_injection, step_timing
from ttvsurvey.injection import InjectionSpec, inject, injected_times
from ttvsurvey.ranking import false_alarm_rate


def test_injected_times_follow_the_sinusoidal_ttv():
    spec = InjectionSpec(period=5.0, t0=1.0, duration=0.1, depth=0.01,
                         amplitude=0.01, super_period=20.0)
    tc = injected_times(np.array([0.0, 20.0]), spec)
    assert np.allclose(tc, [1.0, 6.01, 11.0, 15.99], atol=1e-9)


def test_inject_dims_flux_without_mutating_the_input():
    time = np.linspace(0, 10, 5000)
    flux = np.ones_like(time)
    out = inject(time, flux, InjectionSpec(5.0, 1.0, 0.2, 0.01))
    assert np.isclose(out.min(), 0.99)
    assert np.all(flux == 1.0)


def test_false_alarm_rate_reports_upper_limit_for_zero_events():
    rate, upper, is_limit = false_alarm_rate(0, 30)
    assert rate == 0.0
    assert is_limit
    assert np.isclose(upper, 1 - 0.05 ** (1 / 30))


def test_false_alarm_rate_without_controls_is_unknown():
    rate, upper, _ = false_alarm_rate(0, 0)
    assert np.isnan(rate) and np.isnan(upper)


class _Product:
    def __init__(self, sector, time, flux):
        self.sector = sector
        self.time = types.SimpleNamespace(value=time)
        self.flux = flux
        self.quality = np.where(np.arange(time.size) == 3, 32, 0)
        self.meta = {"FILENAME": f"/x/s{sector}.fits"}


class _Search(list):
    @property
    def target_name(self):
        return [item.name for item in self]

    def __getitem__(self, key):
        if isinstance(key, list):
            return _Search(item for item, keep in zip(self, key) if keep)
        return super().__getitem__(key)


def _fake_lightkurve(monkeypatch):
    time = np.arange(0.0, 5.0, 0.01)

    def item(name, sector):
        return types.SimpleNamespace(
            name=name,
            download=lambda **kw: _Product(sector, time + 10 * sector, np.full(time.size, 2.0)),
        )

    import lightkurve as lk

    monkeypatch.setattr(
        lk, "search_lightcurve",
        lambda target, **kw: _Search([item("42", 1), item("43", 2)])
        if target == "TIC 42" else _Search(),
    )


def test_fetch_keeps_only_the_requested_star_and_caches(tmp_path, monkeypatch):
    _fake_lightkurve(monkeypatch)

    first = lcm.fetch(42, "SPOC", cache=tmp_path)
    again = lcm.fetch(42, "SPOC", cache=tmp_path)

    assert first.meta["sectors"] == [1]
    assert np.allclose(first.flux, 1.0)
    assert first.momentum_dumps.size == 1
    assert np.array_equal(first.time, again.time)
    assert lcm.fetch(7, "QLP", cache=tmp_path) is None
    assert (tmp_path / "TIC7_QLP.missing").exists()
    assert lcm.fetch(7, "QLP", cache=tmp_path) is None


def test_detrend_removes_slow_variation_and_keeps_transits():
    lc = synthetic_lc(amplitude=0.0)
    wavy = lc.flux * (1 + 0.02 * np.sin(2 * np.pi * lc.time / 9))
    ephem = types.SimpleNamespace(period=3.0, t0=1500.5, duration=0.12)

    flat = lcm.detrend(lc, [ephem], ephem.duration, flux=wavy)
    mask = lcm.transit_mask(lc.time, [ephem], durations=0.3)

    assert np.nanstd(flat[~lcm.transit_mask(lc.time, [ephem])]) < 2e-3
    assert np.nanmedian(flat[mask]) == pytest.approx(0.99, abs=2e-3)


@pytest.mark.integration
def test_process_recovers_an_oscillating_transit(fake_fetch, tmp_path):
    record, epochs = step_timing.process(signal_row(), [signal_row()], runs=tmp_path)

    assert record["status"] == "timed"
    assert record["ttv_detected_raw"]
    assert record["amplitude_min"] == pytest.approx(0.02 * 1440, rel=0.3)
    assert len(epochs) == record["n_timed"]
    assert (tmp_path / "TOI-1.01" / "summary.json").exists()


def test_process_records_missing_data_and_failures(fake_fetch, tmp_path):
    missing, _ = step_timing.process(signal_row(tic="999"), [], runs=tmp_path)
    broken, _ = step_timing.process(signal_row(tic="not a number"), [], runs=tmp_path)

    assert missing["status"] == "no_light_curve"
    assert broken["status"].startswith("failed: ValueError")


@pytest.mark.integration
def test_injection_cells_and_summary_have_denominators(fake_fetch, monkeypatch):
    monkeypatch.setattr(step_injection, "PERIODS", (3.0,))
    monkeypatch.setattr(step_injection, "DEPTHS", (0.01,))

    rows = step_injection.host_trials("1", [signal_row()], seed=0)
    trials = pd.DataFrame(rows)
    summary = step_injection.summarize(trials, ["depth", "amplitude_min"])

    assert len(trials) == len(step_injection.AMPLITUDES_MIN)
    assert set(trials.status) == {"ok"}
    assert summary.n.sum() == len(trials)
    assert (summary.planet_route_upper95 >= summary.planet_route_rate).all()
    assert step_injection.host_trials("999", [signal_row()], seed=0) == []
