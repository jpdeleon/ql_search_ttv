"""Step 5: positional match, de-duplication and the signal funnel."""

import numpy as np
import pandas as pd

from ttvsurvey import step_inventory
from ttvsurvey.crossmatch import match_positions, propagate
from ttvsurvey.signals import dedupe_signals

GAIA = 6959000000000000001


def test_propagate_moves_ra_by_proper_motion_over_cos_dec():
    ra, dec = propagate(
        np.array([10.0]), np.array([60.0]), np.array([3600.0]), np.array([0.0]), 10.0
    )
    assert np.isclose(ra[0], 10.0 + 36.0 / 3600 / 0.5)  # 36 arcsec on sky
    assert np.isclose(dec[0], 60.0)


def test_match_uses_epoch_corrected_positions_and_counts_competitors():
    members = pd.DataFrame(
        {
            "gaia_dr3_id": ["6959000000000000001", "6959000000000000002"],
            "ra": [10.0, 10.0],
            "dec": [0.0, 0.0 + 1.5 / 3600],
            "pmra": [0.0, 0.0],
            "pmdec": [1000.0, 0.0],
        }
    )
    stars = pd.DataFrame(
        {"star": ["x"], "ra": [10.0], "dec": [-16.0 / 3600], "epoch": [2000.0],
         "pmra": [0.0], "pmdec": [1000.0]}
    )
    out = match_positions(stars, members, radius_arcsec=2.0)
    assert out.gaia_dr3_id.tolist() == ["6959000000000000001"]
    assert out.sep_arcsec.iloc[0] < 0.01
    assert out.n_competing.iloc[0] == 0


def test_dedupe_signals_prefers_confirmed_and_keeps_aliases():
    signals = pd.DataFrame(
        {
            "planet_id": ["TOI-1.01", "Planet b", "TOI-1.02"],
            "tic_id": ["1", "1", "1"],
            "source": ["toi", "nexsci", "toi"],
            "period": [5.0001, 5.0, 9.0],
        }
    )
    out = dedupe_signals(signals)
    assert sorted(out.planet_id) == ["Planet b", "TOI-1.02"]
    assert out.set_index("planet_id").loc["Planet b", "aliases"] == "Planet b;TOI-1.01"


def test_inventory_keeps_a_funnel_and_matches_young_members(tmp_path, monkeypatch):
    pd.DataFrame(
        {"TIC ID": [5], "TOI": [1.01], "TFOPWG Disposition": ["PC"],
         "TESS Disposition": ["PC"], "RA": ["00:40:00.0"], "Dec": ["00:00:00"],
         "PM RA (mas/yr)": [0.0], "PM Dec (mas/yr)": [0.0], "Period (days)": [3.0],
         "Epoch (BJD)": [2458000.0], "Duration (hours)": [2.0], "Depth (ppm)": [1000.0],
         "TESS Mag": [10.0]}
    ).to_csv(tmp_path / "TOIs.csv", index=False)
    pd.DataFrame(
        {"TIC ID": [6], "CTOI": [6.01], "Promoted to TOI": [np.nan],
         "TFOPWG Disposition": ["FP"], "User Disposition": ["PC"], "RA": [20.0],
         "Dec": [0.0], "PM RA (mas/yr)": [0.0], "PM Dec (mas/yr)": [0.0],
         "Period (days)": [0.0], "Transit Epoch (BJD)": [2458000.0],
         "Duration (hrs)": [1.0], "Depth ppm": [500.0], "TESS Mag": [11.0]}
    ).to_csv(tmp_path / "CTOIs.csv", index=False)

    planets = pd.DataFrame(
        {"pl_name": ["A b", "B b"], "hostname": ["A", "B"], "tic_id": ["TIC 5", "TIC 9"],
         "ttv_flag": [1, 0], "st_age": np.nan, "pl_orbper": [3.0, 4.0],
         "pl_tranmid": 2458000.0, "pl_trandur": 2.0, "pl_trandep": [0.1, 0.11],
         "ra": [10.0, 20.0], "dec": [0.0, 0.0], "sy_pmra": 0.0, "sy_pmdec": 0.0,
         "sy_tmag": [10.0, 10.5]}
    )

    (tmp_path / "catalog").mkdir()
    planets.to_csv(tmp_path / "catalog" / "nexsci_transiting_all.csv", index=False)
    members = pd.DataFrame(
        {"cluster": "young", "gaia_dr3_id": [str(GAIA)], "probability": [0.99],
         "ra": [10.0], "dec": [0.0], "pmra": [0.0], "pmdec": [0.0]}
    )
    (tmp_path / "cache").mkdir()
    members.assign(age_myr=50.0).to_parquet(tmp_path / "cache" / "members_selected.parquet")
    members.iloc[:0].assign(age_myr=[], reason=[]).to_parquet(
        tmp_path / "cache" / "members_audit.parquet"
    )
    monkeypatch.setattr(step_inventory, "load_members", lambda: members)
    for name, value in {
        "CATALOG_DIR": tmp_path / "catalog", "RESULTS_DIR": tmp_path,
        "ROOT": tmp_path, "WAKAI_DIR": tmp_path,
    }.items():
        monkeypatch.setattr(step_inventory, name, value)

    funnel = step_inventory.inventory()

    assert funnel["signal_rows_rejected_fp_fa"] == 1
    young = pd.read_csv(tmp_path / "inventory_young.csv", dtype={"gaia_dr3_id": str})
    assert set(young.gaia_dr3_id) == {str(GAIA)}
