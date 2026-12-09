import json
import subprocess

import numpy as np
import pandas as pd
import pytest

from ttvsurvey import sector_gp, sector_gp_null


def _vetted():
    return pd.DataFrame({
        "tic_id": ["1", "2"], "sector": [3, 4], "tier": [1, 3],
        "verdict": ["survives", "control_also_fires"],
        "ttv_detected_raw": [True, True], "ttv_pvalue_robust": [1e-9, 1e-12],
    })


def test_null_command_adds_injections_to_the_survey_command(tmp_path):
    cmd = sector_gp_null.command("123", 7, tmp_path)

    base = sector_gp.command("123", 7, tmp_path, ql=sector_gp_null.QL_NULL)
    assert cmd[: len(base)] == base
    assert cmd[len(base):] == ["--ttv-null", str(sector_gp_null.INJECTIONS)]


def test_toi580_command_times_the_catalogue_ephemeris(tmp_path):
    cmd = sector_gp_null.toi580_command("81419525", 34, tmp_path)

    values = cmd[cmd.index("--custom-ephem") + 1:]
    assert float(values[0]) == pytest.approx(3012.427542)  # BTJD
    assert float(values[2]) == pytest.approx(1.5498373)
    assert float(values[4]) == pytest.approx(2.729 / 24, abs=1e-6)  # days
    assert "--ttv-null" in cmd


def test_queue_is_the_flagged_star_sectors():
    queue = sector_gp_null.queue_from(_vetted())

    assert list(zip(queue.tic_id, queue.sector, queue.tier)) == [("1", 3, 1), ("2", 4, 3)]


def test_run_queue_uses_the_given_command_and_timeout(tmp_path):
    seen = []

    def runner(cmd, **kwargs):
        seen.append((cmd, kwargs["timeout"]))
        return subprocess.CompletedProcess(cmd, 1, "Traceback", "")

    queue = sector_gp_null.queue_from(_vetted()).head(1)
    sector_gp.run_queue(queue, tmp_path, runner, build=sector_gp_null.command,
                        timeout=sector_gp_null.TIMEOUT_S)

    assert "--ttv-null" in seen[0][0] and seen[0][1] == sector_gp_null.TIMEOUT_S
    assert json.loads((tmp_path / "status.jsonl").read_text())["status"] == "failed"


def test_h5_arrays_are_kept_as_text(tmp_path, monkeypatch):
    data = {"ticid": "1", "sector": 3, "ttv_null_fap": np.float64(0.25),
            "ttv_null_control_statistics": np.array([np.nan, 0.0, 0.5])}

    class FakeIO:
        @staticmethod
        def load(_):
            return data

    monkeypatch.setitem(__import__("sys").modules, "quicklook",
                        type("Q", (), {"h5io": FakeIO}))
    row = sector_gp.read_h5(tmp_path / "x_tls.h5")

    assert row["ttv_null_fap"] == 0.25
    assert row["ttv_null_control_statistics"] == "nan;0;0.5"


@pytest.mark.parametrize("fields, expected", [
    ({"ttv_null_ran": False}, "no_raw_detection"),
    ({"ttv_null_control_fires": True, "ttv_null_injection_reaches": True}, "control_fires"),
    ({"ttv_null_injection_reaches": True}, "injection_reaches"),
    ({"ttv_oc_slope_p": 0.001}, "follows_slope"),
    ({"ttv_oc_rotation_p": 0.001}, "follows_rotation"),
    ({}, "passes_null"),
    # nothing could be timed: neither a control nor an injection
    ({"ttv_null_control_statistics": "nan;nan;nan", "ttv_null_injection_reaches": None},
     "untested"),
    ({"ttv_null_control_statistics": "nan;0.5;nan", "ttv_null_injection_reaches": None},
     "passes_null"),
    ({"ttv_null_control_statistics": "nan;nan;nan"}, "passes_null"),
])
def test_null_verdict_names_the_first_failed_check(fields, expected):
    row = {"ttv_null_ran": True, "ttv_null_control_fires": False,
           "ttv_null_injection_reaches": False, "ttv_oc_slope_p": 0.5,
           "ttv_oc_rotation_p": np.nan, "ttv_null_control_statistics": "0.5;nan;nan",
           **fields}

    assert sector_gp_null.null_verdict(row) == expected


def test_compare_keeps_old_verdicts_and_marks_missing_reruns():
    new = pd.DataFrame({
        "tic_id": ["1"], "sector": [3], "ttv_detected_raw": [True], "ttv_detected": [False],
        "ttv_pvalue_robust": [2e-9], "ttv_null_ran": [True], "ttv_null_control_fires": [True],
        "ttv_null_injection_reaches": [False], "ttv_oc_slope_p": [0.5],
        "ttv_oc_rotation_p": [np.nan], "ttv_null_fap": [0.05],
    })

    table = sector_gp_null.compare(_vetted(), new)

    assert list(table.old_verdict) == ["survives", "control_also_fires"]
    assert list(table.null_verdict) == ["control_fires", "missing"]
    assert table.old_pvalue_robust[0] == 1e-9 and table.ttv_pvalue_robust[0] == 2e-9
