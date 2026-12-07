from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pytest
from conftest import DURATION, PERIOD, T0, synthetic_lc

from ttvsurvey import lightcurves as lcm
from ttvsurvey import step_screen
from ttvsurvey.timing import Ephem
from ttvsurvey.young_timing import analyse


class InlinePool(ThreadPoolExecutor):
    """Stands in for the process pool so monkeypatches apply."""

    def __init__(self, max_workers=1, initializer=None):
        super().__init__(max_workers=1)


@pytest.fixture
def out(tmp_path, monkeypatch):
    monkeypatch.setattr(step_screen, "OUT", tmp_path)
    monkeypatch.setattr(step_screen, "ProcessPoolExecutor", InlinePool)
    return tmp_path


def test_analyse_times_a_signal_and_writes_its_products(tmp_path):
    row = analyse(1, "SPOC", synthetic_lc(0.0), Ephem(PERIOD * 1.001, T0, DURATION), tmp_path)

    assert row["period"] == pytest.approx(PERIOD, rel=1e-4)
    assert row["n_timed"] >= 10
    assert {p.name for p in tmp_path.iterdir()} >= {"TIC1_SPOC.png", "TIC1_SPOC_epochs.csv"}


def test_repeat_writes_one_row_per_star(out, tmp_path, monkeypatch):
    search = tmp_path / "search" / "cluster"
    search.mkdir(parents=True)
    for sector in (1, 2, 3):
        (search / f"GaiaDR3123_s0{sector}_qlp_sc_tls.h5").touch()

    def fake(path):
        sector = int(step_screen.PRODUCT_NAME.search(path).group(2))
        return {"gaia_dr3_id": "123", "sector": sector, "tic_id": 7, "period": 5.2,
                "t0": 1.0, "duration": 0.1, "sde": 12.0, "depth_ppt": 3.0,
                "odd_even": 1.0, "prot": 7.0}

    members = pd.DataFrame([{"gaia_dr3_id": 123, "cluster": "c", "age_myr": 10.0,
                             "probability": 1.0, "ra": 1.0, "dec": 2.0}])
    monkeypatch.setattr(step_screen, "SEARCH", search.parent)
    monkeypatch.setattr(step_screen, "read_product", fake)
    monkeypatch.setattr(step_screen, "known_tics", set)
    monkeypatch.setattr(pd, "read_parquet", lambda path: members)

    step_screen.repeat(1)

    table = pd.read_csv(out / "screen_repeat.csv")
    assert table[["tic_id", "n_match", "repeats", "cluster"]].to_dict("records") == [
        {"tic_id": 7, "n_match": 3, "repeats": True, "cluster": "c"}
    ]


def test_unreadable_search_is_skipped(tmp_path):
    path = tmp_path / "GaiaDR3123_s01_qlp_sc_tls.h5"
    path.write_text("not hdf5")

    assert step_screen.read_product(str(path)) is None


def test_position_retries_failures_but_not_finished_stars(out, monkeypatch):
    star = {"tic_id": 1, "period": 5.2, "ra": 1.0, "dec": 2.0, "repeats": True,
            "known_toi_ctoi": False}
    pd.DataFrame([{"gaia_dr3_id": g, **star} for g in ("1", "2")]).to_csv(
        out / "screen_repeat.csv", index=False
    )
    pd.DataFrame(columns=["gaia_dr3_id"]).to_csv(out / "screen_products.csv", index=False)
    pd.DataFrame(
        [{"gaia_dr3_id": "1", "tic_id": 1, "position": "on_target"},
         {"gaia_dr3_id": "2", "tic_id": 1, "position": "failed: OSError"}]
    ).to_csv(out / "screen_position.csv", index=False)
    seen = []

    def fake(item, products):
        seen.append(item.gaia_dr3_id)
        return {"gaia_dr3_id": item.gaia_dr3_id, "tic_id": 1, "position": "off_target"}

    monkeypatch.setattr(step_screen, "locate", fake)

    step_screen.position()

    assert seen == ["2"]
    result = pd.read_csv(out / "screen_position.csv")
    assert list(result.position) == ["on_target", "off_target"]


def test_time_stage_times_only_on_target_stars(out, monkeypatch):
    base = {"tic_id": 1, "period": PERIOD, "t0": T0, "duration": DURATION}
    pd.DataFrame([{"gaia_dr3_id": "1", **base}, {"gaia_dr3_id": "2", **base, "tic_id": 2}]).to_csv(
        out / "screen_repeat.csv", index=False
    )
    pd.DataFrame(
        [{"gaia_dr3_id": "1", "position": "on_target"}, {"gaia_dr3_id": "2", "position": "off_target"}]
    ).to_csv(out / "screen_position.csv", index=False)
    monkeypatch.setattr(lcm, "fetch", lambda tic, author: synthetic_lc(0.0) if author == "QLP" else None)

    step_screen.time_signals(1)

    result = pd.read_csv(out / "screen_timing.csv")
    assert list(zip(result.tic_id, result.author)) == [(1, "QLP")]
    assert np.isfinite(result.pvalue).all()


def test_failed_reduction_is_recorded(monkeypatch):
    def broken(tic, author):
        raise OSError("down")

    monkeypatch.setattr(lcm, "fetch", broken)
    star = {"tic_id": 1, "period": PERIOD, "t0": T0, "duration": DURATION}

    step_screen.prefetch(1)
    rows = step_screen.time_one(star)

    assert [r["flags"] for r in rows] == ["failed: down"] * 3
