"""Step 1: samples, provenance, review targets and the NExScI fetch."""

import numpy as np
import pandas as pd

from ttvsurvey import step_sample
from ttvsurvey.agol import resolve
from ttvsurvey.provenance import sha256_file, write_snapshot
from ttvsurvey.samples import match_controls, split_holdout
from ttvsurvey.signals import clean_gaia_id


def test_split_holdout_is_deterministic_and_keeps_a_system_together():
    frame = pd.DataFrame({"hostname": ["a", "a", "b", "c", "d", "e"]})
    first, second = split_holdout(frame, fraction=0.4), split_holdout(frame, fraction=0.4)
    assert first.heldout.equals(second.heldout)
    assert first.groupby("hostname").heldout.nunique().max() == 1
    assert first.heldout.sum() >= 1
    assert "heldout" not in frame


def test_match_controls_picks_nearest_in_cadence_without_reuse():
    keys = ["depth_ppt", "n_sectors"]
    bench = pd.DataFrame({"name": ["x", "y"], "exptime": [120, 120],
                          "depth_ppt": [5.0, 5.2], "n_sectors": [2, 2]})
    pool = pd.DataFrame({"name": ["near", "far", "fast"], "exptime": [120, 120, 20],
                         "depth_ppt": [5.1, 12.0, 5.0], "n_sectors": [2, 3, 2]})
    out = match_controls(bench, pool, keys=keys)
    assert out.control.tolist() == ["near", "far"]


def test_write_snapshot_records_query_date_and_checksum(tmp_path):
    path = tmp_path / "x.csv"
    path.write_text("a\n1\n")
    meta = write_snapshot(path, query="select 1", source="here")
    assert meta["sha256"] == sha256_file(path)
    assert meta["query"] == "select 1"
    assert (tmp_path / "x.csv.meta.json").exists()


def test_clean_gaia_id_keeps_all_digits():
    assert clean_gaia_id("Gaia DR3 6223959948995195392") == "6223959948995195392"
    assert clean_gaia_id(np.nan) == ""


def test_resolve_matches_by_name_then_toi_tic_and_keeps_unmatched_systems():
    systems = pd.DataFrame(
        {
            "system": ["Kepler-9", "TOI-5", "GJ 876"],
            "review_name": ["Kepler-9", "TOI-5b", "GJ 876"],
            "toi_number": [np.nan, 5, np.nan],
        }
    )
    planets = pd.DataFrame(
        {
            "planet_id": ["Kepler-9 b", "Kepler-9 c", "Renamed b", "Kepler-90 b"],
            "hostname": ["Kepler-9", "Kepler-9", "Renamed", "Kepler-90"],
            "tic_id": ["1", "1", "77", "2"],
        }
    )
    tois = pd.DataFrame({"TOI": [5.01], "TIC ID": [77]})

    out = resolve(systems, planets, tois)

    assert out[out.system == "Kepler-9"].planet_id.tolist() == ["Kepler-9 b", "Kepler-9 c"]
    assert out[out.system == "TOI-5"].planet_id.tolist() == ["Renamed b"]
    gj = out[out.system == "GJ 876"]
    assert gj.status.tolist() == ["no transiting planet in NExScI"]
    assert gj.planet_id.isna().all()

    candidates = pd.DataFrame({"planet_id": ["TOI-8.01"], "hostname": ["TOI-8"], "tic_id": ["3"]})
    extra = pd.DataFrame({"system": ["TOI-8"], "review_name": ["TOI-8b"], "toi_number": [8]})
    fallback = resolve(extra, planets, tois, candidates)
    assert fallback.status.tolist() == ["TOI candidate"]


def test_sample_saves_snapshots_split_and_controls(tmp_path, monkeypatch):
    planets = pd.DataFrame(
        {"pl_name": ["A b", "B b"], "hostname": ["A", "B"], "tic_id": ["TIC 5", "TIC 9"],
         "ttv_flag": [1, 0], "st_age": np.nan, "pl_orbper": [3.0, 4.0],
         "pl_tranmid": 2458000.0, "pl_trandur": 2.0, "pl_trandep": [0.1, 0.11],
         "ra": [10.0, 20.0], "dec": [0.0, 0.0], "sy_pmra": 0.0, "sy_pmdec": 0.0,
         "sy_tmag": [10.0, 10.5]}
    )


    class Reply:
        def __init__(self, params):
            flagged = "ttv_flag=1" in params["query"]
            self.text = (planets[planets.ttv_flag == 1] if flagged else planets).to_csv(index=False)

        def raise_for_status(self):
            return None

    monkeypatch.setattr(step_sample.requests, "get", lambda url, params, **kw: Reply(params))
    monkeypatch.setattr(step_sample, "CATALOG_DIR", tmp_path / "catalog")
    monkeypatch.setattr(step_sample, "RESULTS_DIR", tmp_path)

    assert step_sample.sample() == {"positives": 1, "controls_matched": 1}
    assert (tmp_path / "catalog" / "nexsci_transiting_ttv.csv.meta.json").exists()
