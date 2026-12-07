import pytest

from ttvsurvey.screen import classify_position, passes_repeat, summarize_star


def product(sector, period, sde=12.0, **extra):
    return {"sector": sector, "period": period, "sde": sde, "t0": 100.0 * sector,
            "duration": 0.1, "depth_ppt": 3.0, "prot": 7.0, **extra}


def test_summarize_counts_sectors_that_agree_on_a_period():
    star = summarize_star([product(1, 5.20), product(2, 5.21), product(3, 5.19), product(4, 13.0)])

    assert (star["n_sectors"], star["n_match"]) == (4, 3)
    assert star["period"] == pytest.approx(5.20)
    assert star["match_sectors"] == [1, 2, 3]


def test_summarize_counts_a_sector_once_across_exposure_variants():
    star = summarize_star([product(1, 5.2), product(1, 5.2, sde=20.0), product(2, 5.2)])

    assert (star["n_sectors"], star["n_match"]) == (2, 2)
    assert star["median_sde"] == pytest.approx(16.0)


def test_summarize_ignores_weak_peaks_when_matching():
    star = summarize_star([product(1, 5.2), product(2, 5.2, sde=4.0), product(3, 5.2, sde=4.0)])

    assert (star["n_sectors"], star["n_match"]) == (3, 1)


def test_summarize_keeps_ephemerides_strongest_first():
    star = summarize_star([product(1, 5.2, sde=10.0), product(2, 5.2, sde=30.0), product(3, 5.2)])

    assert [e["sector"] for e in star["ephemerides"]] == [2, 3, 1]


def test_summarize_without_any_strong_peak_has_no_period():
    star = summarize_star([product(1, 5.2, sde=3.0)])

    assert star["n_match"] == 0
    assert star["ephemerides"] == []


@pytest.mark.parametrize(
    "periods, sde, expected",
    [
        ([5.2, 5.2, 5.2], 12.0, True),
        ([5.2, 5.2], 12.0, False),  # too few sectors
        ([5.2, 5.2, 5.2, 1.7, 2.9, 8.1, 9.9], 12.0, False),  # minority of sectors
        ([5.2, 5.2, 5.2], 8.0, False),  # weak
        ([0.4, 0.4, 0.4], 12.0, False),  # too short: dominated by variability
    ],
)
def test_passes_repeat(periods, sde, expected):
    star = summarize_star([product(i, p, sde=sde) for i, p in enumerate(periods, 1)])

    assert passes_repeat(star) is expected


@pytest.mark.parametrize(
    "offsets, expected",
    [
        ([3.0, 8.0, 15.0], "on_target"),
        ([65.0, 70.0, 71.0], "off_target"),
        ([22.7, 10.2, 39.6], "unresolved"),
        ([5.0], "unresolved"),  # one image is not enough
        ([], "no_data"),
        ([float("nan"), float("nan")], "no_data"),
    ],
)
def test_classify_position(offsets, expected):
    assert classify_position(offsets) == expected
