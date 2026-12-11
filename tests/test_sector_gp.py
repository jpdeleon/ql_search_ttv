import json
import subprocess

import pandas as pd

from ttvsurvey import sector_gp


def _targets():
    return pd.DataFrame({
        "tic_id": ["1", "1", "2", "3", "3", "4"],
        "sector": [5, 40, 7, 8, 9, 10],
        "tmag": [9.0, 9.0, 8.0, 7.0, 7.0, 12.0],
    })


def _young():
    return pd.DataFrame({"tic_id": ["1", "2", "3", "4"], "cluster": "c",
                         "probability": 1.0, "age_myr": 20.0})


def test_queue_orders_tiers_and_keeps_each_star_once():
    known = _young().iloc[[0]]
    pilot = pd.DataFrame({"tic_id": ["1", "2"], "sde": [12.0, 10.0]})
    queue = sector_gp.build_queue(_targets(), _young(), known, pilot, max_tmag=10)
    assert list(zip(queue.tic_id, queue.sector, queue.tier)) == [
        ("1", 40, 1), ("1", 5, 1), ("2", 7, 2), ("3", 9, 3), ("3", 8, 3),
    ]


def test_command_runs_one_sector_with_gp_joint_ttv_search(tmp_path):
    cmd = sector_gp.command("123", 7, tmp_path, ql="ql")
    assert cmd[:6] == ["ql", "run", "--name", "TIC123", "--sector", "7"]
    for flag in ("--ttv-search", "--save"):
        assert flag in cmd
    assert cmd[cmd.index("--flatten-method") + 1] == "gp-joint"


def test_classify_rate_limit_and_missing_product():
    assert sector_gp.classify(1, "HTTP 429 Too Many Requests", []) == "rate_limited"
    assert sector_gp.classify(0, "", ["x_tls.h5"]) == "ok"
    assert sector_gp.classify(1, "Traceback", []) == "failed"


def test_run_queue_logs_and_skips_finished(tmp_path):
    queue = pd.DataFrame({"tic_id": ["1", "2"], "sector": [3, 4], "tier": [1, 1]})
    calls = []

    def runner(cmd, **_):
        calls.append(cmd)
        folder = cmd[cmd.index("--outdir") + 1]
        open(f"{folder}/TIC_tls.h5", "w").close()
        return subprocess.CompletedProcess(cmd, 0, "", "")

    assert sector_gp.run_queue(queue, tmp_path, runner, jobs=1) == 2
    records = [json.loads(l) for l in (tmp_path / "status.jsonl").read_text().splitlines()]
    assert {r["status"] for r in records} == {"ok"}
    assert sector_gp.run_queue(queue, tmp_path, runner, jobs=1) == 0
    assert len(calls) == 2


def test_empirical_screen_requires_calibration_and_finite_agreement():
    from ttvsurvey.sector_gp_vet import empirical_verdict

    good = {"ttv_null_ran": True, "ttv_null_control_fires": False, "ttv_null_fap": 1 / 21, "n_common": 5,
            "agree_r": 0.9, "diff_chi2": 1.0}
    assert empirical_verdict(good) == "passes_screen"
    for override, verdict in [
        ({"ttv_null_ran": False}, "untested"),
        ({"ttv_null_fap": float("nan")}, "untested"),
        ({"ttv_null_fap": 1 / 18}, "empirical_fap"),
        ({"ttv_rotation_alias": True}, "rotation_alias"),
        ({"ttv_null_control_fires": True}, "control_fires"),
        ({"ttv_oc_rotation_p": 0.005}, "follows_rotation"),
        ({"ttv_oc_slope_p": 0.005}, "follows_slope"),
        ({"n_common": 3}, "too_few_common_epochs"),
        ({"agree_r": float("nan")}, "methods_disagree"),
    ]:
        assert empirical_verdict({**good, **override}) == verdict


def test_saturated_tier3_stars_run_last():
    targets = pd.DataFrame({"tic_id": ["5", "6"], "sector": [1, 2], "tmag": [3.0, 8.0]})
    young = pd.DataFrame({"tic_id": ["5", "6"], "cluster": "c", "probability": 1.0,
                          "age_myr": 20.0})
    empty = young.iloc[:0]
    queue = sector_gp.build_queue(targets, young, empty, pd.DataFrame({"tic_id": [], "sde": []}), 10)
    assert list(queue.tic_id) == ["6", "5"]


def test_mast_timeout_is_its_own_retryable_status(tmp_path):
    log = "No data found ...\nTimeoutError: Timeout limit of 600 exceeded."
    assert sector_gp.classify(1, log, []) == "mast_timeout"
    status = tmp_path / "status.jsonl"
    status.write_text(json.dumps({"tic_id": "1", "sector": 2, "tier": 3, "status": "mast_timeout"}) + "\n")
    assert sector_gp.done_keys(status) == set()


def test_old_no_data_records_with_timeout_log_are_retried(tmp_path):
    folder = sector_gp.folder_for("7", 9, tmp_path)
    folder.mkdir(parents=True)
    (folder / "ql.log").write_text("TimeoutError: Timeout limit of 600 exceeded.")
    status = tmp_path / "status.jsonl"
    rows = [{"tic_id": "7", "sector": 9, "tier": 3, "status": "no_data"},
            {"tic_id": "8", "sector": 9, "tier": 3, "status": "no_data"}]
    status.write_text("".join(json.dumps(r) + "\n" for r in rows))
    assert sector_gp.done_keys(status) == {("8", 9)}


def test_backoff_doubles_and_caps():
    assert [sector_gp.backoff_seconds(k) for k in (0, 1, 2, 10)] == [0, 60, 120, 900]


def test_retry_failed_reopens_failed_runs_only(tmp_path):
    status = tmp_path / "status.jsonl"
    rows = [{"tic_id": "1", "sector": 2, "tier": 3, "status": "failed"},
            {"tic_id": "3", "sector": 4, "tier": 3, "status": "ok"}]
    status.write_text("".join(json.dumps(r) + "\n" for r in rows))
    assert sector_gp.done_keys(status) == {("1", 2), ("3", 4)}
    assert sector_gp.done_keys(status, retry=("failed",)) == {("3", 4)}


def test_finish_export_removes_hdf5_from_current_and_retired_folders(tmp_path):
    import pandas as pd
    from ttvsurvey.sector_gp_vet import finish_export

    dest = tmp_path / "for_manual_vetting"
    active = dest / "TIC1_s001"
    retired = dest / "TIC2_s002"
    for folder in (active, retired):
        folder.mkdir(parents=True)
        (folder / "transits.png").touch()
        (folder / "fit.H5").touch()
        (folder / "lightcurve.hdf5").touch()
    index_path = tmp_path / "runs" / "index.csv"
    index = pd.DataFrame([{"folder": active.name, "tic_id": "1"}])
    finish_export(index, dest, index_path, [retired.name])
    assert list(active.iterdir()) == [active / "transits.png"]
    assert not retired.exists()
    assert json.loads(index_path.with_suffix(".summary.json").read_text())["hdf5_products_removed"] == 4
