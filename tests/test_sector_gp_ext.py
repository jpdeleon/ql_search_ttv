import pandas as pd

from ttvsurvey import sector_gp_ext, sector_gp_null


def _young():
    return pd.DataFrame({
        "tic_id": ["1", "2", "3"], "cluster": ["a", "b", "c"],
        "probability": [0.9, 0.8, 0.7], "age_myr": [10.0, 20.0, 30.0],
    })


def _targets():
    return pd.DataFrame({
        "tic_id": ["1", "1", "1", "2", "3", "4"], "sector": [5, 6, 6, 7, 8, 9],
        "tmag": [10.5, 10.5, 10.5, 4.0, 11.5, 9.0],
    })


def test_queue_holds_unsearched_young_sectors_below_the_magnitude_limit():
    searched = pd.DataFrame({"tic_id": ["1"], "sector": [5]})

    queue = sector_gp_ext.build_queue(_targets(), _young(), searched, max_tmag=11.0)

    # star 3 is too faint, star 4 is not a young member, 1/s5 was searched
    assert list(zip(queue.tic_id, queue.sector)) == [("1", 6), ("2", 7)]
    assert list(queue.tier) == [4, 4]
    assert {"cluster", "probability", "age_myr", "tmag"} <= set(queue.columns)


def test_saturated_stars_run_last():
    queue = sector_gp_ext.build_queue(
        _targets(), _young(), pd.DataFrame({"tic_id": [], "sector": []}), max_tmag=11.0)

    assert queue.tic_id.iloc[-1] == "2"


def test_run_uses_the_null_command(tmp_path, monkeypatch):
    seen = {}
    monkeypatch.setattr(sector_gp_ext, "QUEUE", tmp_path / "queue.csv")
    pd.DataFrame({"tic_id": ["1"], "sector": [6], "tier": [4]}).to_csv(
        tmp_path / "queue.csv", index=False)
    monkeypatch.setattr(sector_gp_ext.sg, "run_queue", lambda q, runs, **kw: seen.update(kw))

    sector_gp_ext.run()

    assert seen["build"] is sector_gp_null.command
    assert seen["timeout"] == sector_gp_ext.TIMEOUT_S


def _run(tmp_path, tic, sector, **flags):
    folder = tmp_path / "runs" / f"TIC{tic}" / f"s{sector:03d}"
    folder.mkdir(parents=True)
    (folder / "run_tls.h5").write_bytes(b"data")
    (folder / "ql.log").write_text("log")
    (folder / "plot.png").write_text("png")
    return {
        "tic_id": tic, "sector": sector, "tier": 4, "SDE": 10.0, "ttv_pvalue": 1e-5,
        "ttv_detected": False, "ttv_detected_raw": True, "ttv_rotation_alias": False,
        "ttv_null_ran": True, "ttv_null_control_fires": True,
        "path": str(folder / "run_tls.h5"), **flags,
    }


def test_export_appends_new_flags_and_keeps_existing_rows(tmp_path, monkeypatch):
    dest = tmp_path / "vet"
    dest.mkdir()
    index_path = tmp_path / "runs" / "manual_vetting_index.csv"
    index_path.parent.mkdir()
    pd.DataFrame({"tic_id": ["9"], "sector": [1], "verdict": ["survives"],
                  "folder": ["TIC9_s001"]}).to_csv(index_path, index=False)
    runs = pd.DataFrame([
        _run(tmp_path, "1", 6),
        _run(tmp_path, "2", 7, ttv_detected_raw=False),
    ])
    monkeypatch.setattr(sector_gp_ext.sgv, "method_agreement",
                        lambda path: {"n_common": 5, "agree_r": 0.9, "diff_chi2": 1.0})

    first = sector_gp_ext.export(runs, dest, index_path)
    second = sector_gp_ext.export(runs, dest, index_path)

    index = pd.read_csv(index_path, dtype={"tic_id": str})
    assert (first, second) == (1, 0)
    assert list(index.folder) == ["TIC9_s001", "TIC1_s006"]
    assert index.verdict.iloc[0] == "survives"
    assert index.null_verdict.iloc[1] == "control_fires"
    assert index.agree_r.iloc[1] == 0.9
    assert [p.name for p in dest.rglob("*") if p.is_file()] == ["plot.png"]
