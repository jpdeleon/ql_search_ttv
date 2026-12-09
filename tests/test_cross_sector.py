import numpy as np
import pandas as pd
import pytest

from ttvsurvey.cross_sector import plan, scan, search, template


def test_plan_includes_single_sector_seeds_and_weak_catalog_planets_once():
    frames = pd.DataFrame({
        "tic_id": ["1", "1", "1", "2"], "sector": [1, 3, 7, 2], "SDE": [9, 4, 8, 10],
        "period": [2, 3, 2, 4], "duration": [0.12]*4, "T0": [0, 0, 10, 0],
        "ttv_detected_raw": [False, False, True, True], "ttv_detected": False,
    })
    catalog = pd.DataFrame({"tic_id": ["1"], "planet_id": ["known"], "period": [4.],
                            "t0_bjd": [2457000.], "duration_h": [3.]})
    memberships = pd.concat([catalog.assign(cluster="a"), catalog.assign(cluster="b")])
    (tic, sectors, seeds), = plan(frames.iloc[:2], frames.iloc[2:], memberships)
    assert tic == "1" and len(sectors) == 3
    assert [s[0] for s in seeds] == ["known", "blind-s001"]


@pytest.mark.parametrize("model", ["sinusoid", "quadratic"])
def test_model_scan_profiles_linear_ephemeris_and_recovers_long_signal(model):
    t = np.linspace(0, 360, 73)
    visits = np.column_stack((np.arange(len(t)) // 5, t))
    variation = np.sin(2*np.pi*t/120) if model == "sinusoid" else (t / 180 - 1)**2
    score, best, period = scan(visits, np.ones(len(t), bool), 1.4 + 0.006*t + variation,
                               np.full(len(t), 0.1))
    assert score > 200 and best == model
    if model == "sinusoid":
        assert period == pytest.approx(120)


def test_cross_sector_search_recovers_injected_photometric_signal():
    rng = np.random.default_rng(13)
    period, duration = 2., 0.13
    data = []
    for sector, start in enumerate([0, 40, 103, 147, 202, 251, 309, 395]):
        t = np.arange(start, start+20, 0.004)
        phase = (t - 0.035*np.sin(2*np.pi*t/140)) / period
        f = rng.normal(0, 0.001, len(t)) - 0.012*template(phase, duration/period)
        data.append((sector, t, f))
    seed = ("blind-s001", period * 1.0003, 0.0, duration)
    result = search(data, seed, rng, n_null=31, n_signal=2)
    assert result["status"] == "tested"
    assert result["model"] == "sinusoid"
    assert result["super_period_days"] == pytest.approx(140, rel=0.12)
    assert result["empirical_fap"] <= 0.1
    assert result["n_timed_sectors"] == len(data)


def test_short_baseline_is_accounted_for_without_a_fap():
    t = np.arange(0, 20., 0.02)
    noise = np.random.default_rng(12).normal(0, 0.001, len(t))
    result = search([(1, t, noise), (2, t+22, noise)], ("known", 2., 0, 0.1),
                    np.random.default_rng(15))
    assert result["status"] == "short_baseline_or_few_visits"
    assert result["baseline_days"] < 60
    assert "empirical_fap" not in result


def test_constant_train_is_not_identified_as_long_period_timing_variation():
    rng = np.random.default_rng(16)
    data = []
    for sector, start in enumerate([0, 40, 103, 147, 202, 251, 309, 395]):
        t = np.arange(start, start+20, 0.004)
        f = rng.normal(0, 0.001, len(t)) - 0.012*template(t / 2, 0.065)
        data.append((sector, t, f))
    result = search(data, ("known", 2., 0., 0.13), rng, n_null=31, n_signal=1)
    assert result["status"] == "tested"
    assert result["empirical_fap"] > 0.05
