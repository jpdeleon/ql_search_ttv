"""Step 5: time the gallery's saved TLS leads on cluster members (local files)."""

import json

import numpy as np
import pandas as pd
from conftest import DURATION, PERIOD, T0, synthetic_lc
from quicklook import h5io

from ttvsurvey import step_leads
from ttvsurvey.blends import blend_failures

GAIA = "6959000000000000001"


def _gallery(tmp_path):
    root = tmp_path / "Perren2023"
    (root / "young").mkdir(parents=True)
    lc = synthetic_lc()
    for gaia in (GAIA, "42"):
        h5io.save(
            str(root / "young" / f"Gaia-DR2-{gaia}_s01_tls.h5"),
            {"time_flat": lc.time, "flux_flat": lc.flux, "period": PERIOD, "T0": T0,
             "duration": DURATION, "gaiaid": gaia, "ticid": "7"},
        )
    pd.DataFrame(
        {"filename": [f"Gaia-DR2-{GAIA}_s01_tls.h5", "Gaia-DR2-42_s01_tls.h5", "x_tls.h5"],
         "TIC": [7, 8, 9], "TOI": [None, None, None], "disposition": ["PC", "PC", "FP"]}
    ).to_csv(root / "young_vetted.csv", index=False)
    return root


def test_leads_keeps_a_denominator_from_candidates_to_timed_members(tmp_path, monkeypatch):
    root = _gallery(tmp_path)
    members = tmp_path / "members.parquet"
    pd.DataFrame(
        {"gaia_dr3_id": [GAIA], "cluster": ["young"], "probability": [0.9], "age_myr": [50.0]}
    ).to_parquet(members)
    for name, value in {"GALLERY": root, "MEMBERS": members, "RESULTS_DIR": tmp_path}.items():
        monkeypatch.setattr(step_leads, name, value)

    step_leads.run(workers=1)

    funnel = json.loads((tmp_path / "leads_funnel.json").read_text())
    assert funnel["candidate_files"] == 2
    assert funnel["matched_young_member"] == 1
    assert funnel["timed"] == 1
    out = pd.read_csv(tmp_path / "leads_timing.csv", dtype={"gaia_id": str})
    assert out.gaia_id.tolist() == [GAIA]
    assert bool(out.planet_route_pass.iloc[0])
    assert (tmp_path / "figures" / "leads" / "TIC7.png").stat().st_size > 0


def test_time_lead_records_a_missing_file(tmp_path):
    row = step_leads.time_lead(str(tmp_path / "none_tls.h5"))

    assert row["status"].startswith("failed")


def test_blend_failures_use_centroid_and_secondary_only():
    checks = pd.DataFrame(
        {"planet_id": ["far", "eclipse", "variable", "unknown"],
         "centroid_offset_arcsec": [30.0, 5.0, 5.0, np.nan],
         "secondary_sigma": [0.0, 5.0, 0.0, np.nan],
         "odd_even_sigma": [0.0, 0.0, 20.0, np.nan]}
    )

    assert blend_failures(checks) == {"far", "eclipse"}


def test_candidate_files_finds_searches_in_nested_folders(tmp_path, monkeypatch):
    root = _gallery(tmp_path)
    name = f"Gaia-DR2-{GAIA}_s01_tls.h5"
    (root / "young" / "sc").mkdir()
    (root / "young" / name).rename(root / "young" / "sc" / name)
    monkeypatch.setattr(step_leads, "GALLERY", root)

    found = {p.name: p for p in step_leads.candidate_files()}

    assert found[name].exists()
