"""Step 5 pilot: choose young SPOC 2-minute members and search them with `ql run`."""

import json
import subprocess

import numpy as np
import pandas as pd
import requests
from quicklook import h5io

from ttvsurvey import pilot

GAIA = ["6959000000000000001", "6959000000000000002", "6959000000000000003"]
LIST = "#\n# Full target list\n#\nTICID,Camera,CCD,Tmag,RA,Dec\n{rows}"


def _members():
    return pd.DataFrame(
        {"gaia_dr3_id": GAIA, "cluster": "young", "probability": 0.9,
         "age_myr": [50.0, 50.0, 500.0], "ra": [10.0, 20.0, 30.0], "dec": 0.0,
         "pmra": 0.0, "pmdec": 0.0}
    )


def _targets():
    return pd.DataFrame(
        {"tic_id": ["1", "1", "2", "3"], "ra": [10.0, 10.0, 20.0, 30.0], "dec": 0.0,
         "tmag": [9.0, 9.0, 10.0, 11.0], "sector": [1, 2, 1, 1]}
    )


def test_target_lists_are_cached_and_missing_sectors_are_skipped(tmp_path, monkeypatch):
    calls = []

    def get(url, **kwargs):
        calls.append(url)
        reply = requests.Response()
        reply.status_code = 200 if "S001" in url else 404
        reply._content = LIST.format(rows="5,1,1,9.0,10.0,-1.0\n").encode()
        return reply

    monkeypatch.setattr(pilot.requests, "get", get)

    first = pilot.spoc_targets([1, 2], tmp_path)
    again = pilot.spoc_targets([1], tmp_path)

    assert first.tic_id.tolist() == again.tic_id.tolist() == ["5"]
    assert first.sector.tolist() == [1]
    assert len(calls) == 2


def test_select_keeps_young_unsearched_members_with_their_sectors():
    out = pilot.select(_targets(), _members(), searched_gaia={GAIA[1]}, known_tics=set())

    assert out.tic_id.tolist() == ["1"]
    assert out.sectors.tolist() == ["1,2"]


def test_sample_is_seeded_and_never_larger_than_the_table():
    table = pd.DataFrame({"tic_id": [str(i) for i in range(20)]})

    assert pilot.sample(table, 5).tic_id.tolist() == pilot.sample(table, 5).tic_id.tolist()
    assert len(pilot.sample(table, 50)) == 20


def _fake_ql(returncode=0, text="done", sde=9.0):
    def runner(cmd, **kwargs):
        out = cmd[cmd.index("--outdir") + 1]
        if returncode == 0:
            h5io.save(
                f"{out}/x_tls.h5",
                {"SDE": sde, "period": 3.0, "T0": 1.0, "duration": 0.1,
                 "ttv_detected": np.bool_(False), "ttv_pvalue": 0.4},
            )
        return subprocess.CompletedProcess(cmd, returncode, text, "")

    return runner


def test_run_star_records_search_result_and_cost(tmp_path):
    row = {"tic_id": "1", "sectors": "1,2,3,4,5,6,7,8"}

    result = pilot.run_star(row, tmp_path, runner=_fake_ql())

    assert result["status"] == "ok"
    assert result["sde"] == 9.0
    assert result["n_sectors"] == pilot.MAX_SECTORS
    assert result["output_bytes"] > 0


def test_run_star_records_failures_and_rate_limits(tmp_path):
    row = {"tic_id": "1", "sectors": "1"}

    failed = pilot.run_star(row, tmp_path / "a", runner=_fake_ql(1, "boom"))
    limited = pilot.run_star(
        row, tmp_path / "b", runner=_fake_ql(1, "HTTPError: 429 Client Error: Too Many Requests")
    )

    assert failed["status"] == "failed"
    assert limited["status"] == "rate_limited"


def test_pilot_stops_starting_new_stars_after_a_rate_limit(tmp_path):
    rows = pd.DataFrame({"tic_id": [str(i) for i in range(12)], "sectors": "1"})
    runner = _fake_ql(1, "429 Client Error: Too Many Requests")

    out = pilot.run_pilot(rows, tmp_path, runner=runner)

    assert (out.status == "skipped_after_rate_limit").sum() >= 4


def test_summarize_extrapolates_only_from_completed_stars(tmp_path):
    results = pd.DataFrame(
        {"status": ["ok", "ok", "failed"], "seconds": [100.0, 300.0, 5.0],
         "download_bytes": [2e6, 4e6, 0], "output_bytes": [1e6, 1e6, 0],
         "sde": [12.0, 5.0, np.nan], "ttv_detected": [True, False, False]}
    )

    summary = pilot.summarize(results, eligible=400)

    assert summary["completed"] == 2
    assert summary["leads_sde_at_least_9"] == 1
    assert summary["eligible_days_at_4_jobs"] == round(400 * 200 / 4 / 86400, 2)
    assert summary["eligible_download_gb"] == round(400 * 3e6 / 1e9, 1)
    json.dumps(summary)


def test_single_sector_stars_use_the_single_sector_option(tmp_path):
    commands = []
    fake = _fake_ql()

    def runner(cmd, **kwargs):
        commands.append(cmd)
        return fake(cmd, **kwargs)

    pilot.run_star({"tic_id": "1", "sectors": "13"}, tmp_path, runner=runner)
    pilot.run_star({"tic_id": "2", "sectors": "13,27"}, tmp_path, runner=runner)

    assert commands[0][commands[0].index("--sector") + 1] == "13"
    assert "--sectors" not in commands[0]
    assert commands[1][commands[1].index("--sectors") + 1] == "13,27"
